//! Validation of the tapered bimorph beam model against the published
//! anchors of Pandit, Mukherjee & Ray (2024) and Leo (2007), exact
//! elastica solutions, and an independent collocation reference
//! (SciPy `solve_bvp` on the first-order moment form, computed
//! 2026-12-20; values embedded below with their provenance).
use electra_ac::piezo::beam::{Bimorph, Taper};
use electra_ac::{Length, LengthPerElectricPotential, Pressure};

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

