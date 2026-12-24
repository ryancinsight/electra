//! Validation of the tapered bimorph beam model against the published
//! anchors of Pandit, Mukherjee & Ray (2024) and Leo (2007), exact
//! elastica solutions, and an independent collocation reference
//! (SciPy `solve_bvp` on the first-order moment form, computed
//! 2026-12-20; values embedded below with their provenance).
use electra_ac::piezo::beam::{
    BeamError, BeamLoad, Bimorph, BimorphSpec, ElectricalDrive, SolverConfig, Taper, blocked_force,
    critical_axial_load, peak_energy, solve,
};
use electra_ac::{
    ElasticModulus, ElectricFieldStrength, ElectricPotential, Force, Length,
    LengthPerElectricPotential, Torque,
};

const L_LEO: f64 = 35.8e-3;

fn leo_beam() -> Bimorph {
    // APC 856 bimorph of Leo (2007) as worked in Pandit et al. (2024):
    // two piezoelectric layers, no substrate.
    Bimorph::new(BimorphSpec {
        length: Length::from_base(L_LEO),
        width: Length::from_base(5e-3),
        piezo_modulus: ElasticModulus::from_base(1e12 / 15.0),
        substrate_modulus: ElasticModulus::from_base(0.0),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(260e-12),
        piezo_layer_root: Length::from_base(0.25e-3),
        substrate_root: Length::from_base(0.0),
        piezo_taper: Taper::Uniform,
        substrate_taper: Taper::Uniform,
    })
    .unwrap()
}

fn tapered_beam(piezo: Taper, substrate: Taper) -> Bimorph {
    Bimorph::new(BimorphSpec {
        length: Length::from_base(100e-3),
        width: Length::from_base(10e-3),
        piezo_modulus: ElasticModulus::from_base(1e12 / 15.0),
        substrate_modulus: ElasticModulus::from_base(100e9),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(260e-12),
        piezo_layer_root: Length::from_base(0.25e-3),
        substrate_root: Length::from_base(0.5e-3),
        piezo_taper: piezo,
        substrate_taper: substrate,
    })
    .unwrap()
}

fn rel(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs()
}

#[test]
fn section_coefficients_match_the_paper_worked_values() {
    // Pandit et al. (2024): (YI)_c = 3.4722e-3 N m^2, M_p = 5.4166e-9
    // N m^2/V for the Leo bimorph.
    let section = leo_beam().section(0.0);
    assert!(rel(section.flexural_rigidity.into_base(), 3.4722e-3) < 1e-4);
    assert!(
        rel(
            section.piezo_moment_per_field.quantity().into_base(),
            5.4166e-9
        ) < 1e-4
    );
}

#[test]
fn leo_free_displacement_matches_paper_and_exact_arc() {
    // Paper: nondimensional free displacement 0.0055847 (their method),
    // 0.00558659 (small-deflection literature value). The exact
    // elastica value for a pure end moment Mbar is (1 - cos Mbar)/Mbar
    // with Mbar = 0.0111696: 0.0055847419.
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(50.0)),
        ..Default::default()
    };
    let sol = solve(&leo_beam(), &load, &SolverConfig::default()).unwrap();
    let w_bar = sol.tip_vertical().into_base() / L_LEO;
    assert!(rel(w_bar, 0.00558474193695416) < 1e-9, "w_bar = {w_bar}");
    // The dimensional free displacement is Leo's 0.2 mm to the accuracy
    // of the small-deflection limit.
    assert!(rel(sol.tip_vertical().into_base(), 0.2e-3) < 1e-3);
}

#[test]
fn leo_blocked_force_check_from_the_paper() {
    // Paper: with the 50 V drive applied and Pbar = -16.7577e-3 (the
    // nondimensional form of Leo's 45.4 mN blocked force), the tip
    // displacement is -1.0970e-6 (nondimensional). Independent
    // collocation reference: -1.0963e-6.
    let beam = leo_beam();
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    let p = -16.7577e-3 * yi / (L_LEO * L_LEO);
    let load = BeamLoad {
        tip_force: Force::from_base(p),
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(50.0)),
        ..Default::default()
    };
    let sol = solve(&beam, &load, &SolverConfig::default()).unwrap();
    let w_bar = sol.tip_vertical().into_base() / L_LEO;
    assert!(w_bar < 0.0 && w_bar.abs() < 5e-6, "w_bar = {w_bar}");
    assert!((w_bar - (-1.0963e-6)).abs() < 1e-9, "w_bar = {w_bar}");
}

#[test]
fn blocked_force_recovers_leos_value() {
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(50.0)),
        ..Default::default()
    };
    let p = blocked_force(&leo_beam(), &load, &SolverConfig::default()).unwrap();
    assert!(p.into_base() < 0.0, "blocked force must oppose the drive");
    assert!(rel(p.into_base().abs(), 45.4e-3) < 2e-3);
}

#[test]
fn pure_end_moment_is_the_exact_circular_arc() {
    // For P = 0 the elastica under end moment Mbar is a circular arc:
    // w/L = (1 - cos Mbar)/Mbar, x/L = sin(Mbar)/Mbar exactly.
    let beam = leo_beam();
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    for (mbar, w_ref, x_ref) in [
        (1.0, 0.4596976941318603, 0.8414709848078965),
        (2.25, 0.7236327212101062, 0.345810309727965),
    ] {
        let load = BeamLoad {
            tip_moment: Torque::from_base(mbar * yi / L_LEO),
            ..Default::default()
        };
        let sol = solve(&beam, &load, &SolverConfig::default()).unwrap();
        assert!(rel(sol.tip_vertical().into_base() / L_LEO, w_ref) < 1e-9);
        assert!(rel(sol.tip_horizontal().into_base() / L_LEO, x_ref) < 1e-9);
        assert!(rel(sol.tip_slope().into_base(), mbar) < 1e-12);
    }
}

#[test]
fn free_displacement_has_an_interior_maximum() {
    // Pandit et al. Fig. 5: the large-deflection free displacement
    // peaks near Mbar = 2.25 (figure reading); the exact elastica peak
    // of (1 - cos M)/M is at M = 2.3307. The solver's curve must peak
    // in between the small-deflection line and that point.
    let beam = leo_beam();
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    let mut best = (0.0_f64, 0.0_f64);
    for k in 0..=28 {
        let mbar = 0.25 + 0.125 * k as f64;
        let load = BeamLoad {
            tip_moment: Torque::from_base(mbar * yi / L_LEO),
            ..Default::default()
        };
        let sol = solve(&beam, &load, &SolverConfig::default()).unwrap();
        let w = sol.tip_vertical().into_base();
        if w > best.1 {
            best = (mbar, w);
        }
    }
    assert!((2.2..=2.45).contains(&best.0), "peak at Mbar = {}", best.0);
}

#[test]
fn combined_load_case_matches_collocation_reference() {
    // The paper's bvp4c cross-check case, Pbar = Mbar = 1 (figure-only
    // in the paper), against the independent collocation reference. The
    // paper's linearised load increments miss it by 8e-4 at 100 steps.
    let beam = leo_beam();
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    let load = BeamLoad {
        tip_force: Force::from_base(yi / (L_LEO * L_LEO)),
        tip_moment: Torque::from_base(yi / L_LEO),
        ..Default::default()
    };
    let sol = solve(&beam, &load, &SolverConfig::default()).unwrap();
    let w_bar = sol.tip_vertical().into_base() / L_LEO;
    let x_bar = sol.tip_horizontal().into_base() / L_LEO;
    assert!(
        (w_bar - 0.6062054688272289).abs() < 1e-11,
        "w_bar = {w_bar}"
    );
    assert!(
        (x_bar - 0.7093495436103215).abs() < 2e-11,
        "x_bar = {x_bar}"
    );
    assert!((sol.tip_slope().into_base() - 1.2903714379).abs() < 1e-9);
}

/// Load `P L^2 / (YI)`, then slope, deflection and reach of the tip over the length
/// from the elliptic integrals of Bisshopp and Drucker (1945), 30 digits.
#[test]
fn a_tip_force_gives_the_exact_elastica() {
    let beam = leo_beam();
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    for (p_bar, [slope, w, x], limit) in [
        (
            1.,
            [0.461351949711879, 0.30172077379981355, 0.9435667637166231],
            1e-10,
        ),
        (
            5.,
            [1.215368117611681, 0.7137915236119127, 0.6123716392755701],
            1e-9,
        ),
        (
            10.,
            [1.4302855388038576, 0.8106090248802965, 0.4450044022462487],
            1e-8,
        ),
        (
            50.,
            [1.5679819015714367, 0.9171554473035876, 0.19999960395040237],
            1e-6,
        ),
    ] {
        for sign in [1., -1.] {
            let load = BeamLoad {
                tip_force: Force::from_base(sign * p_bar * yi / (L_LEO * L_LEO)),
                ..Default::default()
            };
            let sol = solve(&beam, &load, &SolverConfig::default()).unwrap();
            let over = |v: Length| v.into_base() / L_LEO;
            assert!(
                (sign * sol.tip_slope().into_base() - slope).abs() < limit,
                "{p_bar}"
            );
            assert!(
                (sign * over(sol.tip_vertical()) - w).abs() < limit,
                "{p_bar}"
            );
            assert!((over(sol.tip_horizontal()) - x).abs() < limit, "{p_bar}");
        }
    }
}

/// A strong force keeps the beam on its only stable shape, whatever the limit of load
/// increments. A solver that shoots from the clamp loses this shape near 185 and finds
/// a coiled one instead. References: the elliptic integrals with 60 digits.
#[test]
fn strong_forces_stay_on_the_stable_shape() {
    let beam = leo_beam();
    let yi = beam.section(0.0).flexural_rigidity.into_base();
    for (p_bar, w) in [
        (185., 0.956932124559),
        (200., 0.958578643761),
        (300., 0.966179604255),
        (400., 0.970710678119),
        (1000., 0.981475806347),
    ] {
        let load = BeamLoad {
            tip_force: Force::from_base(p_bar * yi / (L_LEO * L_LEO)),
            ..Default::default()
        };
        for load_steps in [100, 1000] {
            let config = SolverConfig {
                intervals: 200,
                load_steps,
            };
            let tip = solve(&beam, &load, &config).unwrap().tip_vertical();
            let error = (tip.into_base() / L_LEO - w).abs();
            assert!(error < 5e-8, "{p_bar} with {load_steps} steps: {error:e}");
        }
    }
    // At this load the beam turns within less than one interval at the clamp.
    let load = BeamLoad {
        tip_force: Force::from_base(1e5 * yi / (L_LEO * L_LEO)),
        ..Default::default()
    };
    assert_eq!(
        solve(&beam, &load, &SolverConfig::default()).unwrap_err(),
        BeamError::Config
    );
}

/// Both layers tapered to the given ratio, under `P L^2 / (YI)` of the clamp section. The
/// thin tip bends a thousand times more easily than the root. References: SciPy DOP853
/// from the tip to the clamp with a relative tolerance of 1e-13.
#[test]
fn strong_tapers_need_no_more_load_increments() {
    for (tip_ratio, p_bar, w) in [
        (0.3, 5., 0.7476911217807858),
        (0.2, 1., 0.5016705911767154),
        (0.15, 0.5, 0.37701819009179466),
        (0.1, 0.1, 0.1293670141011957),
    ] {
        let taper = Taper::Linear { tip_ratio };
        let beam = tapered_beam(taper.clone(), taper);
        let yi = beam.section(0.0).flexural_rigidity.into_base();
        let load = BeamLoad {
            tip_force: Force::from_base(p_bar * yi / 0.01),
            ..Default::default()
        };
        // Four increments are enough for each of them.
        let config = SolverConfig {
            intervals: 200,
            load_steps: 4,
        };
        let tip = solve(&beam, &load, &config).unwrap().tip_vertical();
        assert!(rel(tip.into_base() / 0.1, w) < 1e-7, "{tip_ratio}: {tip:?}");
    }
}

/// The load increments only lead to the solution. Their limit does not change it, and
/// a limit that is too low for the load is an error instead of a wrong shape.
#[test]
fn the_result_does_not_depend_on_the_load_increments() {
    let beam = tapered_beam(
        Taper::Linear { tip_ratio: 0.5 },
        Taper::Linear { tip_ratio: 1.3 },
    );
    let yi = beam.section(0.5).flexural_rigidity.into_base();
    let load = BeamLoad {
        tip_force: Force::from_base(11.5 * yi / 0.01),
        tip_moment: Torque::from_base(3. * yi / 0.1),
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(300.0)),
    };
    let tip = |load_steps| {
        let config = SolverConfig {
            intervals: 200,
            load_steps,
        };
        solve(&beam, &load, &config).map(|shape| shape.tip_vertical().into_base())
    };
    let expected = tip(100).unwrap();
    for steps in [50, 1000] {
        assert_eq!(tip(steps).unwrap(), expected, "{steps}");
    }
    assert_eq!(tip(2).unwrap_err(), BeamError::Config);
}

/// Halving the grid divides the error by sixteen on a smooth taper.
#[test]
fn grid_error_is_of_fourth_order() {
    let beam = tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform);
    let load = BeamLoad {
        tip_force: Force::from_base(0.5),
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(100.0)),
        ..Default::default()
    };
    let tip = |intervals| {
        let config = SolverConfig {
            intervals,
            load_steps: 100,
        };
        solve(&beam, &load, &config)
            .unwrap()
            .tip_vertical()
            .into_base()
    };
    let exact = tip(400);
    let order = ((tip(10) - exact) / (tip(20) - exact)).log2();
    assert!((3.7..4.3).contains(&order), "order {order}");
}

#[test]
fn tapered_cases_match_collocation_reference() {
    // Independent collocation reference (see module note), V = 100 V
    // per layer: uniform D0, piezo-taper D1, substrate-taper D2, and
    // D1 under a 0.5 N tip force D3. Tip vertical displacements (m).
    let config = SolverConfig::default();
    let drive = ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(100.0));
    let cases: [(Bimorph, BeamLoad, f64); 4] = [
        (
            tapered_beam(Taper::Uniform, Taper::Uniform),
            BeamLoad {
                drive,
                ..Default::default()
            },
            0.0011011319621,
        ),
        (
            tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform),
            BeamLoad {
                drive,
                ..Default::default()
            },
            0.0013449324498,
        ),
        (
            tapered_beam(Taper::Uniform, Taper::Linear { tip_ratio: 0.5 }),
            BeamLoad {
                drive,
                ..Default::default()
            },
            0.0013013372172,
        ),
        (
            tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform),
            BeamLoad {
                tip_force: Force::from_base(0.5),
                drive,
                ..Default::default()
            },
            0.0047676018338,
        ),
    ];
    for (beam, load, expected) in &cases {
        let sol = solve(beam, load, &config).unwrap();
        let w = sol.tip_vertical().into_base();
        assert!(rel(w, *expected) < 1e-10, "w = {w}, expected {expected}");
    }
}

#[test]
fn voltage_drive_and_uniform_field_differ_under_piezo_taper() {
    // With the piezoelectric layer tapered to half at the tip, holding
    // the per-layer voltage constant doubles the tip field, while a
    // uniform field does not. Reference values: 0.0013449324498 (V)
    // vs 0.0010978730983 (E). The two drives must not be conflated.
    let beam = tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform);
    let config = SolverConfig::default();
    let by_voltage = solve(
        &beam,
        &BeamLoad {
            drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(100.0)),
            ..Default::default()
        },
        &config,
    )
    .unwrap();
    let by_field = solve(
        &beam,
        &BeamLoad {
            drive: ElectricalDrive::UniformField(electra_ac::ElectricFieldStrength::from_base(
                100.0 / 0.25e-3,
            )),
            ..Default::default()
        },
        &config,
    )
    .unwrap();
    assert!(rel(by_voltage.tip_vertical().into_base(), 0.0013449324498) < 1e-10);
    assert!(rel(by_field.tip_vertical().into_base(), 0.0010978730983) < 1e-10);
}

#[test]
fn tapered_blocked_force_matches_reference() {
    let beam = tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform);
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(100.0)),
        ..Default::default()
    };
    let p = blocked_force(&beam, &load, &SolverConfig::default()).unwrap();
    assert!(
        rel(p.into_base(), -0.1959130644) < 1e-9,
        "p = {}",
        p.into_base()
    );
}

/// The force search returns a point next to the sign change of the tip displacement.
#[test]
fn blocked_force_brackets_the_zero_displacement() {
    let config = SolverConfig {
        intervals: 40,
        load_steps: 40,
    };
    for (ratio, volts) in [(0.4, 5.0), (0.7, -80.0), (1.8, 300.0)] {
        let beam = tapered_beam(Taper::Linear { tip_ratio: ratio }, Taper::Uniform);
        let load = BeamLoad {
            drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(volts)),
            ..Default::default()
        };
        let force = blocked_force(&beam, &load, &config).unwrap();
        let tip = |scale: f64| {
            let load = BeamLoad {
                tip_force: force * scale,
                ..load
            };
            let shape = solve(&beam, &load, &config).unwrap();
            shape.tip_vertical().into_base()
        };
        assert!(tip(1.0 - 1e-10) * tip(1.0 + 1e-10) < 0.0, "{ratio}");
    }
}

#[test]
fn tapering_increases_free_displacement_for_both_configurations() {
    // The qualitative headline of Ray & Pandit (2026), at the
    // reference operating point: both taper configurations deflect
    // more than the prismatic beam under the same voltage.
    let config = SolverConfig::default();
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(100.0)),
        ..Default::default()
    };
    let uniform = solve(
        &tapered_beam(Taper::Uniform, Taper::Uniform),
        &load,
        &config,
    )
    .unwrap()
    .tip_vertical()
    .into_base();
    for beam in [
        tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform),
        tapered_beam(Taper::Uniform, Taper::Linear { tip_ratio: 0.5 }),
    ] {
        let w = solve(&beam, &load, &config)
            .unwrap()
            .tip_vertical()
            .into_base();
        assert!(w > uniform, "tapered {w} must exceed uniform {uniform}");
    }
}

#[test]
fn small_deflection_tapered_limit_matches_quadrature() {
    // At vanishing drive the elastica reduces to the linear theory
    // delta_v = int_0^L (L - s) Q(s)/(YI)(s) ds, evaluated here by
    // independent quadrature over the public section API.
    let beam = tapered_beam(Taper::Linear { tip_ratio: 0.5 }, Taper::Uniform);
    let voltage = 0.01;
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(voltage)),
        ..Default::default()
    };
    let sol = solve(&beam, &load, &SolverConfig::default()).unwrap();
    let length = 100e-3;
    let panels = 4000;
    let mut integral = 0.0;
    for i in 0..=panels {
        let s_bar = i as f64 / panels as f64;
        let section = beam.section(s_bar);
        let tp = beam.piezo_thickness(s_bar).into_base();
        let field = ElectricFieldStrength::from_base(voltage / tp);
        let kappa = section.piezo_moment_per_field.moment(field).into_base()
            / section.flexural_rigidity.into_base();
        let weight = if i == 0 || i == panels {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        integral += weight * (1.0 - s_bar) * kappa;
    }
    let expected = integral * length * length / (3.0 * panels as f64);
    let actual = sol.tip_vertical().into_base();
    assert!(
        rel(actual, expected) < 1e-8,
        "actual {actual}, quadrature {expected}"
    );
}

#[test]
fn buckling_loads_match_euler_and_reference() {
    // Prismatic: the Euler load pi^2 (YI) / (4 L^2) = 6.6846890948 N.
    let p = critical_axial_load(&leo_beam(), &SolverConfig::default()).unwrap();
    assert!(rel(p.into_base(), 6.6846890948) < 1e-8);
    // Substrate-tapered reference beam: first determinant crossing at
    // 11.1091803763 N (independent IVP reference). A blind root-find
    // over a wide bracket lands on a higher mode (1571.9 N); the scan
    // must return the first crossing.
    let beam = tapered_beam(Taper::Uniform, Taper::Linear { tip_ratio: 0.5 });
    let p = critical_axial_load(&beam, &SolverConfig::default()).unwrap();
    assert!(
        rel(p.into_base(), 11.1091803763) < 1e-10,
        "p = {}",
        p.into_base()
    );
}

#[test]
fn peak_energy_is_half_blocked_force_times_free_displacement() {
    let load = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(50.0)),
        ..Default::default()
    };
    let energy = peak_energy(&leo_beam(), &load, &SolverConfig::default()).unwrap();
    // 0.5 * 45.4 mN * 0.2 mm = 4.54e-6 J at the literature values.
    assert!(rel(energy.into_base(), 4.54e-6) < 1e-2);
}

#[test]
fn unit_taper_ratio_recovers_the_uniform_beam() {
    let a = tapered_beam(Taper::Uniform, Taper::Uniform);
    let b = tapered_beam(
        Taper::Linear { tip_ratio: 1.0 },
        Taper::Sampled(vec![1.0, 1.0, 1.0]),
    );
    for s_bar in [0.0, 0.25, 0.5, 0.75, 1.0] {
        assert_eq!(a.section(s_bar), b.section(s_bar));
    }
}
#[test]
fn invalid_inputs_are_rejected() {
    let bad_length = Bimorph::new(BimorphSpec {
        length: Length::from_base(0.0),
        width: Length::from_base(5e-3),
        piezo_modulus: ElasticModulus::from_base(1e11),
        substrate_modulus: ElasticModulus::from_base(0.0),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(260e-12),
        piezo_layer_root: Length::from_base(0.25e-3),
        substrate_root: Length::from_base(0.0),
        piezo_taper: Taper::Uniform,
        substrate_taper: Taper::Uniform,
    });
    assert_eq!(bad_length.unwrap_err(), BeamError::Geometry);
    let bad_taper = Bimorph::new(BimorphSpec {
        length: Length::from_base(35.8e-3),
        width: Length::from_base(5e-3),
        piezo_modulus: ElasticModulus::from_base(1e11),
        substrate_modulus: ElasticModulus::from_base(0.0),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(260e-12),
        piezo_layer_root: Length::from_base(0.25e-3),
        substrate_root: Length::from_base(0.0),
        piezo_taper: Taper::Linear { tip_ratio: 0.0 },
        substrate_taper: Taper::Uniform,
    });
    assert_eq!(bad_taper.unwrap_err(), BeamError::Taper);
    let odd_grid = SolverConfig {
        intervals: 101,
        load_steps: 10,
    };
    assert_eq!(
        solve(&leo_beam(), &BeamLoad::default(), &odd_grid).unwrap_err(),
        BeamError::Config
    );
    let nan_drive = BeamLoad {
        drive: ElectricalDrive::VoltagePerLayer(ElectricPotential::from_base(f64::NAN)),
        ..Default::default()
    };
    assert_eq!(
        solve(&leo_beam(), &nan_drive, &SolverConfig::default()).unwrap_err(),
        BeamError::Load
    );
}

/// At equal field, forces scale with the square of the beam size. The root
/// searches must therefore resolve micrometre beams as well as centimetre ones.
#[test]
fn blocked_force_and_buckling_load_are_scale_invariant() {
    let scaled = |s: f64| {
        let beam = Bimorph::new(BimorphSpec {
            length: Length::from_base(0.05 * s),
            width: Length::from_base(0.005 * s),
            piezo_modulus: ElasticModulus::from_base(60e9),
            substrate_modulus: ElasticModulus::from_base(100e9),
            piezo_strain_coefficient: LengthPerElectricPotential::from_base(200e-12),
            piezo_layer_root: Length::from_base(2e-4 * s),
            substrate_root: Length::from_base(2e-4 * s),
            piezo_taper: Taper::Uniform,
            substrate_taper: Taper::Uniform,
        })
        .unwrap();
        let load = BeamLoad {
            drive: ElectricalDrive::UniformField(ElectricFieldStrength::from_base(1e5)),
            ..Default::default()
        };
        let config = SolverConfig::default();
        (
            blocked_force(&beam, &load, &config).unwrap().into_base() / (s * s),
            critical_axial_load(&beam, &config).unwrap().into_base() / (s * s),
        )
    };
    let (force, buckling) = scaled(1.);
    for s in [1e-2, 1e-4, 1e-5] {
        let (f, p) = scaled(s);
        assert!(
            (f / force - 1.).abs() < 1e-7,
            "scale {s:e}: {f:e} {force:e}"
        );
        assert!((p / buckling - 1.).abs() < 1e-9, "scale {s:e}");
    }
}
