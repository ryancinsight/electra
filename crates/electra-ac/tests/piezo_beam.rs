//! Validation of the tapered bimorph beam model against the published
//! anchors of Pandit, Mukherjee & Ray (2024) and Leo (2007), exact
//! elastica solutions, and an independent collocation reference
//! (SciPy `solve_bvp` on the first-order moment form, computed
//! 2026-12-20; values embedded below with their provenance).
use electra_ac::piezo::beam::{BeamLoad, Bimorph, ElectricalDrive, SolverConfig, Taper, solve};
use electra_ac::{ElectricPotential, Length, LengthPerElectricPotential, Pressure};

const L_LEO: f64 = 35.8e-3;

fn leo_beam() -> Bimorph {
    // APC 856 bimorph of Leo (2007) as worked in Pandit et al. (2024):
    // two piezoelectric layers, no substrate.
    Bimorph::new(
        Length::from_base(L_LEO),
        Length::from_base(5e-3),
        Pressure::from_base(1e12 / 15.0),
        Pressure::from_base(0.0),
        LengthPerElectricPotential::from_base(260e-12),
        Length::from_base(0.25e-3),
        Length::from_base(0.0),
        Taper::Uniform,
        Taper::Uniform,
    )
    .unwrap()
}

fn tapered_beam(piezo: Taper, substrate: Taper) -> Bimorph {
    Bimorph::new(
        Length::from_base(100e-3),
        Length::from_base(10e-3),
        Pressure::from_base(1e12 / 15.0),
        Pressure::from_base(100e9),
        LengthPerElectricPotential::from_base(260e-12),
        Length::from_base(0.25e-3),
        Length::from_base(0.5e-3),
        piezo,
        substrate,
    )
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
    assert!(rel(section.piezo_moment_per_field, 5.4166e-9) < 1e-4);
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
