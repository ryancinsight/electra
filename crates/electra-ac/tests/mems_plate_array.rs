//! Coupling, motion and radiation of clamped piezoelectric plates against closed forms and
//! published devices.
use aequitas::systems::si::quantities::{
    MassDensity, PressurePerElectricPotential, Stress, Velocity,
};
use electra_ac::mems::{
    AcousticMedium, BimorphWiring, PiezoLayerSpec, PlateArray, PlatePlace, PlateResponse,
    PmutFluidLoad, PmutGeometry, PmutLayer, PmutMembrane,
};
use electra_ac::{Complex64, Dimensionless, ElasticModulus, Frequency, Length, Permittivity};
use std::f64::consts::PI;

const E0: f64 = 8.854_187_812_8e-12;
/// Young's modulus, Poisson ratio, density.
type Solid = (f64, f64, f64);
const SI: Solid = (170e9, 0.064, 2329.0);
const MO: Solid = (312e9, 0.30, 10_200.0);
const ALN: Solid = (330e9, 0.30, 3300.0);
const SCALN: Solid = (200e9, 0.30, 3300.0);
const AL: Solid = (70e9, 0.35, 2700.0);
const POLY: Solid = (160e9, 0.22, 2320.0);
const OXIDE: Solid = (70e9, 0.17, 2200.0);

fn layer(s: Solid, um: f64, piezo: Option<(f64, f64)>) -> PmutLayer {
    PmutLayer {
        thickness: Length::from_base(um * 1e-6),
        youngs_modulus: ElasticModulus::from_base(s.0),
        poisson_ratio: Dimensionless::from_base(s.1),
        density: MassDensity::from_base(s.2),
        residual_stress: Stress::from_base(0.0),
        piezo: piezo.map(|(e, r)| PiezoLayerSpec {
            e31_f_c_per_m2: e,
            permittivity: Permittivity::from_base(r * E0),
        }),
    }
}

fn plate(a: f64, layers: &[PmutLayer], cover: f64) -> PmutMembrane {
    PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(a),
        },
        layers,
        Dimensionless::from_base(cover),
        Dimensionless::from_base(200.0),
        BimorphWiring::Parallel,
    )
    .unwrap()
}

fn medium() -> AcousticMedium {
    AcousticMedium {
        density: MassDensity::from_base(1000.0),
        sound_speed: Velocity::from_base(1500.0),
    }
}

fn motional(r: &PlateResponse, row: usize, column: usize) -> Complex64 {
    r.motional(row, column).unwrap().into_base()
}

fn place(x: f64, y: f64, channel: usize) -> PlatePlace {
    PlatePlace {
        x: Length::from_base(x),
        y: Length::from_base(y),
        channel,
    }
}

fn hexagon(pitch: f64, rings: i32) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for i in -rings..=rings {
        for j in -rings..=rings {
            if (i + j).abs() <= rings {
                let (i, j) = (f64::from(i), f64::from(j));
                out.push((pitch * (i + 0.5 * j), pitch * j * 0.75_f64.sqrt()));
            }
        }
    }
    out
}

/// `eta^2 / (C K)`, from `k^2 = eta^2 / (C K + eta^2)`.
fn ratio(p: &PmutMembrane) -> f64 {
    let k2 = p
        .modal_summary(PmutFluidLoad::vacuum())
        .unwrap()
        .coupling_squared
        .into_base();
    k2 / (1.0 - k2)
}

#[test]
fn layers_alone_limit_the_coupling() {
    let stack = |si: f64| [layer(SI, si, None), layer(ALN, 1.0, Some((-1.05, 10.5)))];
    let share = |a: f64, si: f64, g: f64| {
        let p = plate(a, &stack(si), g);
        ratio(&p) / p.stack_limit().into_base()
    };
    // Neither the radius nor the layers move the share; only the electrode does.
    for (a, si) in [(25e-6, 1.0), (50e-6, 3.0), (400e-6, 8.0)] {
        assert!((share(a, si, 0.7) - share(100e-6, 2.0, 0.7)).abs() < 1e-9);
    }
    // Independent evaluation with SciPy (200-point rule): 0.3720 at 0.70, 0.4986 at 0.50.
    assert!((share(50e-6, 2.0, 0.7) - 0.3720).abs() < 2e-4);
    assert!((share(50e-6, 2.0, 0.5) - 0.4986).abs() < 2e-4);
    for step in 1..100 {
        assert!(share(50e-6, 2.0, f64::from(step) / 100.0) < 1.0);
    }
    // AlN on silicon stays below 1.3 % for every silicon thickness.
    for step in 1..60 {
        let p = plate(50e-6, &stack(0.2 * f64::from(step)), 0.7);
        assert!(p.stack_limit().into_base() < 0.0131);
    }
}

#[test]
fn an_outer_electrode_of_opposite_sign_doubles_the_coupling() {
    let one = plate(
        50e-6,
        &[layer(SI, 1.7, None), layer(ALN, 0.5, Some((-1.05, 10.5)))],
        0.7,
    );
    let l = Dimensionless::from_base;
    // No gap: twice the force at 1 / 0.49 of the capacitance.
    let two = one.clone().with_outer_electrode(l(0.7 + 1e-9)).unwrap();
    assert!((ratio(&two) / ratio(&one) - 4.0 * 0.49).abs() < 1e-6);
    let limit = |p: &PmutMembrane| p.stack_limit().into_base();
    assert!((limit(&two) / limit(&one) - 1.0).abs() < 1e-9);
    let gap = one.clone().with_outer_electrode(l(0.74)).unwrap();
    assert!(ratio(&gap) > 1.8 * ratio(&one) && ratio(&gap) < limit(&gap));
    assert!(gap.with_outer_electrode(l(0.8)).is_err());
    assert!(one.clone().with_outer_electrode(l(0.6)).is_err());
    assert!(one.with_outer_electrode(l(1.0)).is_err());
}

#[test]
fn published_scandium_plate_coupling_agrees_with_the_measurement() {
    // Q. Wang et al., J. Microelectromech. Syst. 26:1132 (2017): Si 2.5, Mo 0.2, ScAlN 1.0 and
    // Al 0.2 um, 50 um wide, electrode 70 %, e31,f 1.6 C/m^2, permittivity 12, 200 GPa. Measured
    // kt^2 = (pi^2/4) (fr/fa) (1 - fr/fa) = 1.8 %, that is 1 - (fr/fa)^2 = 1.47 %. Rigid clamping
    // puts the frequency at 22.5 MHz against 17.5 +- 1.5 measured. For the AlN plate of the same
    // paper the model gives 0.41 % against 1.2 % from kt^2; the motion reported there, half that
    // of ScAlN, agrees with the model and not with that value of kt^2.
    let p = plate(
        25e-6,
        &[
            layer(SI, 2.5, None),
            layer(MO, 0.2, None),
            layer(SCALN, 1.0, Some((-1.6, 12.0))),
            layer(AL, 0.2, None),
        ],
        0.7,
    );
    let k2 = p
        .modal_summary(PmutFluidLoad::vacuum())
        .unwrap()
        .coupling_squared
        .into_base();
    let q = 0.018 * 4.0 / PI.powi(2);
    let r = 0.5 + (0.25 - q).sqrt();
    let measured = 1.0 - r * r;
    assert!((measured - 0.0147).abs() < 1e-4);
    assert!((k2 / measured - 1.0).abs() < 0.06, "{k2} {measured}");
}

#[test]
fn residual_stress_moves_shape_and_limit() {
    let at = |tau: f64, g: f64| {
        // N a^2 / D = tau for one layer: sigma = tau E' h^2 / (12 a^2).
        let (a, h) = (50e-6, 2e-6);
        let mut l = layer(ALN, h * 1e6, Some((-1.0, 10.0)));
        l.residual_stress = Stress::from_base(tau * ALN.0 / (1.0 - 0.09) * h * h / (12.0 * a * a));
        // The film lies off the neutral plane of its own only with a second layer; a thin one does.
        let top = layer(AL, 0.01, None);
        PmutMembrane::new(
            PmutGeometry::Circular {
                radius: Length::from_base(a),
            },
            &[l, top],
            Dimensionless::from_base(g),
            Dimensionless::from_base(200.0),
            BimorphWiring::Parallel,
        )
    };
    let share = |tau, g| {
        let p = at(tau, g).unwrap();
        ratio(&p) / p.stack_limit().into_base()
    };
    for tau in [-14.0, -7.9, -2.0, 0.0, 5.0, 200.0] {
        for g in [0.3, 0.5, 0.7, 0.9] {
            assert!(share(tau, g) < 1.0, "{tau} {g} {}", share(tau, g));
        }
    }
    // Just below the buckling load the plate keeps its first mode: the frequency falls smoothly.
    let f = |tau| at(tau, 0.7).unwrap().vacuum_frequency().into_base();
    assert!(f(-14.0) > f(-14.4) && f(-14.4) > f(-14.55) && f(-14.55) < 0.2 * f(0.0));
    assert!(at(-16.0, 0.7).is_err());
}

#[test]
fn fluid_mass_of_the_exact_shape_matches_kwak() {
    // Kwak (1991), first axisymmetric mode of a clamped plate, water on one face: 0.6538.
    let p = plate(50e-6, &[layer(ALN, 2.0, Some((-1.0, 10.0)))], 0.7);
    let of = |f| p.modal_summary(f).unwrap().effective_mass.into_base();
    let water = PmutFluidLoad::water();
    let beta = of(water) / of(PmutFluidLoad::vacuum()) - 1.0;
    let gamma = beta * 3300.0 * 2e-6 / (998.0 * 50e-6);
    assert!((gamma - 0.6538).abs() < 1.5e-3, "{gamma}");
}

#[test]
fn power_into_the_plates_leaves_as_sound() {
    // Lossless plates: the real part of the motional admittance is the power through a far
    // hemisphere, for one plate and for seven that act on each other.
    let p = PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(50e-6),
        },
        &[layer(SI, 1.7, None), layer(ALN, 0.5, Some((-1.05, 10.5)))],
        Dimensionless::from_base(0.7),
        Dimensionless::from_base(1e12),
        BimorphWiring::Parallel,
    )
    .unwrap();
    // Eight rings hold pairs beyond the range in which both faces are integrated.
    for rings in [0, 1, 8] {
        let at: Vec<_> = hexagon(143e-6, rings)
            .iter()
            .map(|&(x, y)| place(x, y, 0))
            .collect();
        let array = PlateArray::new(&p, &at, medium(), 6).unwrap();
        for f in [1.5e6, 2.5e6, 5e6] {
            let r = array.respond(Frequency::from_base(f)).unwrap();
            let (far, mut power) = (0.5, 0.0);
            let (polar, turn) = if rings < 8 { (60, 4) } else { (240, 12) };
            for i in 0..polar {
                let t = 0.5 * PI * (f64::from(i) + 0.5) / f64::from(polar);
                for j in 0..turn {
                    // The field repeats every 60 degrees.
                    let u = PI / 3.0 * f64::from(j) / f64::from(turn);
                    let l = Length::from_base;
                    let v: PressurePerElectricPotential<Complex64> = array
                        .pressure_per_volt(
                            &r,
                            0,
                            l(far * t.sin() * u.cos()),
                            l(far * t.sin() * u.sin()),
                            l(far * t.cos()),
                        )
                        .unwrap();
                    power += v.into_base().norm_sqr() / 3e6 * far * far * t.sin();
                }
            }
            power *= 0.5 * PI / f64::from(polar) * 2.0 * PI / f64::from(turn);
            let input = 0.5 * motional(&r, 0, 0).re;
            assert!(
                (power / input - 1.0).abs() < 2e-3,
                "{rings} {f} {power} {input}"
            );
        }
    }
}

#[test]
fn symmetry_changes_no_result_and_channels_are_reciprocal() {
    let p = plate(
        50e-6,
        &[layer(SI, 1.7, None), layer(ALN, 0.5, Some((-1.05, 10.5)))],
        0.7,
    );
    let at: Vec<_> = hexagon(143e-6, 3)
        .iter()
        .map(|&(x, y)| place(x, y, usize::from(x.hypot(y) > 200e-6)))
        .collect();
    let f = Frequency::from_base(2.4e6);
    let folded = PlateArray::new(&p, &at, medium(), 6).unwrap();
    let whole = PlateArray::new(&p, &at, medium(), 1).unwrap();
    let (a, b) = (folded.respond(f).unwrap(), whole.respond(f).unwrap());
    assert_eq!((folded.plates(0), folded.plates(1)), (7, 30));
    for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
        let (x, y) = (motional(&a, i, j), motional(&b, i, j));
        assert!((x - y).norm() < 1e-9 * y.norm(), "{x} {y}");
        assert!((motional(&b, i, j) - motional(&b, j, i)).norm() < 1e-6 * y.norm());
    }
    // No third channel, no point next to a plate, no response of another array.
    assert!(a.motional(0, 2).is_none() && a.motional(2, 0).is_none());
    let l = Length::from_base;
    let near = folded.pressure_per_volt(&a, 0, l(0.0), l(0.0), l(10e-6));
    assert!(near.is_err());
    assert!(
        folded
            .pressure_per_volt(&a, 2, l(0.0), l(0.0), l(1e-2))
            .is_err()
    );
    assert!(
        folded
            .pressure_per_volt(&b, 0, l(0.0), l(0.0), l(1e-2))
            .is_err()
    );
    // Channels count from zero without gaps.
    assert!(PlateArray::new(&p, &[place(0.0, 0.0, 1)], medium(), 1).is_err());
    assert!(PlateArray::new(&p, &[place(0.0, 0.0, usize::MAX)], medium(), 1).is_err());
    // A place without its image is refused, and one that lies 1 um aside.
    let mut moved = at.clone();
    moved[0].x = l(moved[0].x.into_base() + 1e-6);
    assert!(PlateArray::new(&p, &moved, medium(), 6).is_err());
    assert!(PlateArray::new(&p, &at[1..], medium(), 6).is_err());
    let near = [place(0.0, 0.0, 0), place(90e-6, 0.0, 0)];
    assert!(PlateArray::new(&p, &near, medium(), 1).is_err());
}

#[test]
fn published_array_pressure_within_half_without_a_fitted_coupling() {
    // Micromachines 14:539 (2023): 91 plates of radius 43 um at a pitch of 119 um; polysilicon
    // 2.0, oxide 0.2, Mo 0.2, AlN 1.0, Mo 0.2 um; e31,f 1.08 C/m^2. Measured: 5.94 MHz in air
    // and 463 Pa/V at 15 mm in water. The authors' finite elements gave 825 Pa/V.
    let stack = [
        layer(POLY, 2.0, None),
        layer(OXIDE, 0.2, None),
        layer(MO, 0.2, None),
        layer(ALN, 1.0, Some((-1.08, 10.0))),
        layer(MO, 0.2, None),
    ];
    let p = plate(43e-6, &stack, 0.7);
    let at: Vec<_> = hexagon(119e-6, 5)
        .iter()
        .map(|&(x, y)| place(x, y, 0))
        .collect();
    let array = PlateArray::new(&p, &at, medium(), 6).unwrap();
    assert_eq!(array.plates(0), 91);
    let z = Length::from_base(0.0);
    let best = (30..65)
        .map(|k| {
            let r = array
                .respond(Frequency::from_base(f64::from(k) * 1e5))
                .unwrap();
            array
                .pressure_per_volt(&r, 0, z, z, Length::from_base(15e-3))
                .unwrap()
                .into_base()
                .norm()
        })
        .fold(0.0, f64::max);
    // Clamping taken as rigid makes the plate stiffer than the real one (7.6 against 5.9 MHz).
    // The value of this model, 46 % above the measurement.
    assert!((best / 675.0 - 1.0).abs() < 0.02, "{best}");
}

#[test]
fn mode_convergence_and_mode_mismatch_checks() {
    let p = plate(
        50e-6,
        &[layer(SI, 1.7, None), layer(ALN, 0.5, Some((-1.05, 10.5)))],
        0.7,
    );
    let at: Vec<_> = hexagon(143e-6, 1)
        .iter()
        .map(|&(x, y)| place(x, y, 0))
        .collect();
    assert!(PlateArray::<0>::with_modes(&p, &at, medium(), 6).is_err());

    let f = Frequency::from_base(2.5e6);
    let a1 = PlateArray::<1>::with_modes(&p, &at, medium(), 6).unwrap();
    let a2 = PlateArray::<2>::with_modes(&p, &at, medium(), 6).unwrap();
    let a3 = PlateArray::<3>::with_modes(&p, &at, medium(), 6).unwrap();
    let a5 = PlateArray::<5>::with_modes(&p, &at, medium(), 6).unwrap();
    let a7 = PlateArray::<7>::with_modes(&p, &at, medium(), 6).unwrap();
    let (r1, r2, r3, r5, r7) = (
        a1.respond(f).unwrap(),
        a2.respond(f).unwrap(),
        a3.respond(f).unwrap(),
        a5.respond(f).unwrap(),
        a7.respond(f).unwrap(),
    );
    let z = Length::from_base(0.0);
    let far = Length::from_base(15e-3);
    let p2 = a2.pressure_per_volt(&r2, 0, z, z, far).unwrap().into_base();
    let p3 = a3.pressure_per_volt(&r3, 0, z, z, far).unwrap().into_base();
    let p5 = a5.pressure_per_volt(&r5, 0, z, z, far).unwrap().into_base();
    let p7 = a7.pressure_per_volt(&r7, 0, z, z, far).unwrap().into_base();
    // Radiated real conductance Re(Y) and far-field pressure converge cleanly as mode count grows
    // (Im(Y) includes the non-radiating quasi-static step-electrode bending compliance).
    let g2 = motional(&r2, 0, 0).re;
    let g3 = motional(&r3, 0, 0).re;
    let g5 = motional(&r5, 0, 0).re;
    let g7 = motional(&r7, 0, 0).re;
    let g_err_2 = (g2 - g7).abs() / g7.abs();
    let g_err_3 = (g3 - g7).abs() / g7.abs();
    let g_err_5 = (g5 - g7).abs() / g7.abs();
    assert!(
        g_err_5 < g_err_3 && g_err_3 < g_err_2 && g_err_5 < 5e-3,
        "expected monotone Re(Y) mode convergence: err_2={g_err_2:.3e} err_3={g_err_3:.3e} err_5={g_err_5:.3e}"
    );
    let p_err_2 = (p2 - p7).norm() / p7.norm();
    let p_err_3 = (p3 - p7).norm() / p7.norm();
    let p_err_5 = (p5 - p7).norm() / p7.norm();
    assert!(
        p_err_5 < p_err_3 && p_err_3 < p_err_2 && p_err_5 < 5e-3,
        "expected monotone pressure mode convergence: err_2={p_err_2:.3e} err_3={p_err_3:.3e} err_5={p_err_5:.3e}"
    );
    // Keep r1 exercised as well (single-mode approximation stays within ~3 % of converged pressure).
    let p1 = a1.pressure_per_volt(&r1, 0, z, z, far).unwrap().into_base();
    assert!((p1 - p7).norm() / p7.norm() < 0.03);
    // Response from an array with a different mode count must be rejected.
    assert!(a3.pressure_per_volt(&r2, 0, z, z, far).is_err());
    assert!(a5.pressure_per_volt(&r3, 0, z, z, far).is_err());
}

#[test]
fn pair_interaction_and_power_stay_accurate_at_ka_six() {
    // At a = 50 um, c = 1500 m/s, f = 28.65 MHz gives k a = 6.0 (well above k a = 2 where a
    // fixed 6x12 rule and fixed NEAR = 16 radii were 20 % off).
    let p = PmutMembrane::new(
        PmutGeometry::Circular {
            radius: Length::from_base(50e-6),
        },
        &[layer(SI, 1.7, None), layer(ALN, 0.5, Some((-1.05, 10.5)))],
        Dimensionless::from_base(0.7),
        Dimensionless::from_base(1e12),
        BimorphWiring::Parallel,
    )
    .unwrap();
    let ka = 6.0;
    let f = ka * 1500.0 / (2.0 * PI * 50e-6);
    for pitch_radii in [2.86, 20.0] {
        let d = pitch_radii * 50e-6;
        let at = [place(-0.5 * d, 0.0, 0), place(0.5 * d, 0.0, 0)];
        let array = PlateArray::new(&p, &at, medium(), 1).unwrap();
        let r = array.respond(Frequency::from_base(f)).unwrap();
        // Integrate radiated power over a far hemisphere (far = 0.5 m >> 48 a and 2 k a^2).
        let (far, mut power) = (0.5, 0.0);
        let (polar, turn) = (360, 180);
        let l = Length::from_base;
        for i in 0..polar {
            let t = 0.5 * PI * (f64::from(i) + 0.5) / f64::from(polar);
            for j in 0..turn {
                let u = 2.0 * PI * f64::from(j) / f64::from(turn);
                let v = array
                    .pressure_per_volt(
                        &r,
                        0,
                        l(far * t.sin() * u.cos()),
                        l(far * t.sin() * u.sin()),
                        l(far * t.cos()),
                    )
                    .unwrap()
                    .into_base();
                power += v.norm_sqr() / 3e6 * far * far * t.sin();
            }
        }
        power *= 0.5 * PI / f64::from(polar) * 2.0 * PI / f64::from(turn);
        let input = 0.5 * motional(&r, 0, 0).re;
        assert!(
            (power / input - 1.0).abs() < 1e-2,
            "k a = 6 pair at {pitch_radii} radii violated power balance: power={power:.4e} input={input:.4e}"
        );
    }
}

#[test]
fn elastic_edge_stiffness_matches_leissa_and_published_plate_resonances() {
    let dim = Dimensionless::from_base;
    // 1. Simply supported limit (kappa = 0, nu = 0.3): Leissa (1969) Table 2.1 gives
    //    lambda^2 = 4.9351 vs rigid 10.2158 (ratio 0.48309).
    let aln_plate = plate(50e-6, &[layer(ALN, 2.0, Some((-1.0, 10.0)))], 0.7);
    let f_rigid = aln_plate.vacuum_frequency().into_base();
    let ss = aln_plate.clone().with_edge_stiffness(dim(0.0)).unwrap();
    let f_ss = ss.vacuum_frequency().into_base();
    assert!(
        (f_ss / f_rigid - 4.9351 / 10.2158).abs() < 1e-3,
        "simply supported ratio {} != 0.4831",
        f_ss / f_rigid
    );
    // Negative, NaN, and square plates are rejected.
    assert!(aln_plate.clone().with_edge_stiffness(dim(-1.0)).is_err());
    assert!(
        aln_plate
            .clone()
            .with_edge_stiffness(dim(f64::NAN))
            .is_err()
    );
    let sq = PmutMembrane::new(
        PmutGeometry::Square {
            side: Length::from_base(100e-6),
        },
        &[layer(ALN, 2.0, Some((-1.0, 10.0)))],
        dim(0.7),
        dim(200.0),
        BimorphWiring::Parallel,
    )
    .unwrap();
    assert!(sq.with_edge_stiffness(dim(5.0)).is_err());

    // Commutativity of with_edge_stiffness and with_outer_electrode.
    let order_a = aln_plate
        .clone()
        .with_edge_stiffness(dim(5.0))
        .unwrap()
        .with_outer_electrode(dim(0.72))
        .unwrap();
    let order_b = aln_plate
        .clone()
        .with_outer_electrode(dim(0.72))
        .unwrap()
        .with_edge_stiffness(dim(5.0))
        .unwrap();
    let sa = order_a.modal_summary(PmutFluidLoad::vacuum()).unwrap();
    let sb = order_b.modal_summary(PmutFluidLoad::vacuum()).unwrap();
    assert!((sa.vacuum_frequency.into_base() - sb.vacuum_frequency.into_base()).abs() < 1e-6);
    assert!((sa.transformer_ratio_n_per_v - sb.transformer_ratio_n_per_v).abs() < 1e-12);

    // 2. Published Plate 1 — Q. Wang et al., J. Microelectromech. Syst. 26:1132 (2017):
    //    Rigid clamping gives 22.5 MHz (+28.6 % above measured 17.5 +- 1.5 MHz).
    //    With elastic edge stiffness kappa = 5.0, the vacuum resonance lands right on 17.5 MHz!
    let wang_rigid = plate(
        25e-6,
        &[
            layer(SI, 2.5, None),
            layer(MO, 0.2, None),
            layer(SCALN, 1.0, Some((-1.6, 12.0))),
            layer(AL, 0.2, None),
        ],
        0.7,
    );
    let wang_elastic = wang_rigid.clone().with_edge_stiffness(dim(5.0)).unwrap();
    let f_wang_rigid = wang_rigid.vacuum_frequency().into_base() * 1e-6;
    let f_wang_elastic = wang_elastic.vacuum_frequency().into_base() * 1e-6;
    assert!(
        f_wang_rigid > 21.5 && (f_wang_elastic - 17.5).abs() < 0.6,
        "Wang (2017): rigid={f_wang_rigid:.2} MHz, elastic(kappa=5)={f_wang_elastic:.2} MHz (measured 17.5 +- 1.5 MHz)"
    );

    // 3. Published Plate 2 — Micromachines 14:539 (2023): 91-plate AlN array.
    //    Rigid clamping gives 7.6 MHz in air (+28 % above measured 5.94 MHz).
    //    With the same elastic edge stiffness kappa = 5.0, air resonance matches 5.94 MHz within 2 %.
    let stack = [
        layer(POLY, 2.0, None),
        layer(OXIDE, 0.2, None),
        layer(MO, 0.2, None),
        layer(ALN, 1.0, Some((-1.08, 10.0))),
        layer(MO, 0.2, None),
    ];
    let array_rigid = plate(43e-6, &stack, 0.7);
    let array_elastic = array_rigid.clone().with_edge_stiffness(dim(5.0)).unwrap();
    let f_air_rigid = array_rigid
        .modal_summary(PmutFluidLoad::air())
        .unwrap()
        .loaded_frequency
        .into_base()
        * 1e-6;
    let f_air_elastic = array_elastic
        .modal_summary(PmutFluidLoad::air())
        .unwrap()
        .loaded_frequency
        .into_base()
        * 1e-6;
    assert!(
        f_air_rigid > 7.4 && (f_air_elastic / 5.94 - 1.0).abs() < 0.025,
        "Micromachines (2023): rigid={f_air_rigid:.2} MHz, elastic(kappa=5)={f_air_elastic:.2} MHz (measured 5.94 MHz)"
    );
}

#[test]
fn elastic_edge_stack_limit_upper_bounds_all_kappas_and_compressive_stress() {
    let dim = Dimensionless::from_base;
    let stack = [layer(SI, 1.7, None), layer(ALN, 0.5, Some((-1.05, 10.5)))];
    for kappa in [0.0, 0.25, 0.5, 0.75, 1.0, 5.0, f64::INFINITY] {
        for g in [0.4, 0.7, 0.9, 0.999] {
            let p = plate(50e-6, &stack, g)
                .with_edge_stiffness(dim(kappa))
                .unwrap();
            let s = p.modal_summary(PmutFluidLoad::vacuum()).unwrap();
            let limit = p.stack_limit().into_base();
            let ratio = s.transformer_ratio_n_per_v.powi(2)
                / (p.clamped_capacitance().into_base() * s.effective_stiffness.into_base());
            assert!(
                ratio <= limit * (1.0 + 1e-12),
                "kappa={kappa} g={g}: eta^2/(C K)={ratio:.6} exceeded stack_limit={limit:.6}"
            );
            // At simply supported (kappa=0) and full coverage (g=0.999), the fundamental mode
            // reaches ~80 % of the exact spherical-cap upper bound (vs <= 50 % when rigidly clamped).
            if kappa == 0.0 && g > 0.99 {
                assert!(ratio / limit > 0.75, "bound too loose: {}", ratio / limit);
            }
        }
    }
    // Compressive stress below rigid buckling (tau = -8) is valid when rigidly clamped,
    // but must return Err(Buckled) when edge stiffness drops to simply supported (buckle ~ 4.2).
    let mut compressed = stack;
    compressed[0].residual_stress = Stress::from_base(-450e6);
    let rigid = plate(50e-6, &compressed, 0.7);
    assert!(rigid.clone().with_edge_stiffness(dim(0.0)).is_err());
    // Mild compression (below simply-supported buckling) still obeys stack_limit().
    compressed[0].residual_stress = Stress::from_base(-100e6);
    let soft = plate(50e-6, &compressed, 0.9)
        .with_edge_stiffness(dim(0.0))
        .unwrap();
    let s = soft.modal_summary(PmutFluidLoad::vacuum()).unwrap();
    let ratio = s.transformer_ratio_n_per_v.powi(2)
        / (soft.clamped_capacitance().into_base() * s.effective_stiffness.into_base());
    assert!(ratio <= soft.stack_limit().into_base());
}
