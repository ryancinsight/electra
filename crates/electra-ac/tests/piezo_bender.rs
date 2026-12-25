//! Bimorph as sensor and resonator against exact beam solutions, a published model and
//! reciprocity with the large-deflection solver.
use aequitas::systems::si::quantities::{Mass, MassDensity, MomentOfInertia};
use electra_ac::{
    Complex64, Dimensionless, ElasticModulus, ElectricPotential, Force, Frequency, Length,
    LengthPerElectricPotential, Permittivity, PortImpedance, Torque,
    piezo::{
        Bender, BenderError, BenderSpec, TipMass, Wiring,
        beam::{BeamError, BeamLoad, Bimorph, BimorphSpec, SolverConfig, Taper, solve},
    },
};

const FREE_PERMITTIVITY: f64 = 15.66e-9;

fn beam(piezo: Taper, substrate: Taper) -> Bimorph {
    Bimorph::new(BimorphSpec {
        length: Length::from_base(50.8e-3),
        width: Length::from_base(31.8e-3),
        piezo_modulus: ElasticModulus::from_base(66e9),
        substrate_modulus: ElasticModulus::from_base(105e9),
        piezo_strain_coefficient: LengthPerElectricPotential::from_base(190e-12),
        piezo_layer_root: Length::from_base(0.26e-3),
        substrate_root: Length::from_base(0.14e-3),
        piezo_taper: piezo,
        substrate_taper: substrate,
    })
    .unwrap()
}
fn spec(wiring: Wiring, mass: f64, inertia: f64) -> BenderSpec {
    BenderSpec {
        permittivity: Permittivity::from_base(FREE_PERMITTIVITY),
        piezo_density: MassDensity::from_base(7800.),
        substrate_density: MassDensity::from_base(9000.),
        wiring,
        tip: TipMass {
            mass: Mass::from_base(mass),
            inertia: MomentOfInertia::from_base(inertia),
        },
    }
}
fn uniform(wiring: Wiring, mass: f64, inertia: f64) -> Bender {
    let beam = beam(Taper::Uniform, Taper::Uniform);
    Bender::new(beam, spec(wiring, mass, inertia)).unwrap()
}
fn tapered(wiring: Wiring) -> Bender {
    let beam = beam(
        Taper::Linear { tip_ratio: 0.6 },
        Taper::Linear { tip_ratio: 1.5 },
    );
    Bender::new(beam, spec(wiring, 0., 0.)).unwrap()
}
fn quality(q: f64) -> Dimensionless {
    Dimensionless::from_base(q)
}
fn rel(a: f64, b: f64) -> f64 {
    (a / b - 1.).abs()
}
fn volts(v: f64) -> ElectricPotential {
    ElectricPotential::from_base(v)
}
fn newtons(f: f64) -> Force {
    Force::from_base(f)
}

/// Tip mass and inertia, then frequency, modal mass at the tip and force factor of five
/// modes: roots of the characteristic equation of the uniform beam and quadrature of
/// its shapes with 40 digits.
type Modes = ([f64; 2], [[f64; 3]; 5]);
const MODES: [Modes; 2] = [
    (
        [0., 0.],
        [
            [119.8826229324272, 0.00214691976, 0.002161070256432425],
            [751.2915735663227, 0.00214691976, 0.007505671528334306],
            [2103.638160443985, 0.00214691976, 0.01232215849090832],
            [4122.29120384035, 0.00214691976, 0.01726323185564005],
            [6814.442730979797, 0.00214691976, 0.02219487692859006],
        ],
    ),
    (
        [0.012, 2e-7],
        [
            [45.92017413438306, 0.01420880011926696, 0.002337252540708761],
            [457.7424661911835, 0.4508284118879296, 0.06999539198610505],
            [1116.122442555837, 0.9508581369133633, -0.1185008795969103],
            [2279.433298995434, 0.4098090787558405, -0.04053017523031613],
            [4232.830264897083, 0.620292580625953, -0.02524170878554401],
        ],
    ),
];

#[test]
fn modes_match_the_exact_uniform_beam() {
    for ([mass, inertia], modes) in MODES {
        let bender = uniform(Wiring::Series, mass, inertia);
        for (index, [frequency, tip, factor]) in modes.into_iter().enumerate() {
            let mode = bender.mode(index, quality(50.)).unwrap();
            // The error of cubic elements grows with the fourth power of the wave number.
            let limit = 1e-9 * 3_f64.powi(index as i32);
            let f = mode.frequency.into_base();
            assert!(rel(f, frequency) < limit, "{index}: {f} {frequency}");
            assert!(rel(mode.mass.into_base(), tip) < 1e-7, "{index}");
            let alpha = mode.force_factor.into_base();
            assert!(rel(alpha, factor) < 1e-7, "{index}: {alpha}");
            // Branch and mechanical port are the same mode in two units.
            let inductance = mode.mass.into_base() / (alpha * alpha);
            assert!(rel(mode.branch.inductance.into_base(), inductance) < 1e-12);
            let compliance = alpha * alpha / mode.stiffness.into_base();
            assert!(rel(mode.branch.capacitance.into_base(), compliance) < 1e-12);
        }
    }
}

/// Z. Machu, O. Rubes, O. Sevecek, Z. Hadas, Sensors 21, 6759 (2021), table 3, for this
/// bimorph in series: stiffness 1218.10 N/m of the first shape without a tip mass,
/// 14.1 g with a tip mass of 12 g added, and 41.2 nF.
#[test]
fn stiffness_mass_and_capacitance_match_a_published_model() {
    let bender = uniform(Wiring::Series, 0., 0.);
    let mode = bender.mode(0, quality(50.)).unwrap();
    assert!((mode.stiffness.into_base() - 1218.1).abs() < 0.05);
    assert!((mode.mass.into_base() + 0.012 - 0.0141).abs() < 0.05e-3);
    // The paper cuts 41.25 nF to three digits.
    assert!((bender.clamped_capacitance().into_base() - 4.12e-8).abs() < 0.01e-8);
}

/// Impedance of the coupled uniform beam with a tip mass from its differential equation
/// and boundary conditions with 40 digits, lossless.
#[test]
fn equivalent_circuit_matches_the_exact_beam() {
    let circuit = uniform(Wiring::Series, 0.012, 2e-7)
        .bvd::<5>(quality(1e9))
        .unwrap();
    for (hz, reactance, limit) in [
        (10., -333434.3019234936, 1e-9),
        (100., -38150.79689830603, 1e-7),
        (700., -5577.483542460138, 1e-6),
        (2000., -1935.064223404153, 1e-4),
    ] {
        let PortImpedance::Finite(z) = circuit.at(Frequency::from_base(hz)).unwrap() else {
            panic!("open port");
        };
        let z: Complex64 = z.into_base();
        assert!(rel(z.im, reactance) < limit, "{hz} Hz: {z:?}");
    }
}

/// Closed forms of the uniform cantilever, and both connections of the same layers.
#[test]
fn static_response_matches_closed_forms() {
    let series = uniform(Wiring::Series, 0.012, 2e-7);
    let charge = |b: &Bender, f, m| {
        b.short_circuit_charge(newtons(f), Torque::from_base(m))
            .into_base()
    };
    assert!(
        rel(
            series.clamped_capacitance().into_base(),
            4.124777510769231e-8
        ) < 1e-13
    );
    assert!(rel(series.free_capacitance().into_base(), 4.750145101428484e-8) < 1e-13);
    assert!(rel(charge(&series, 1., 0.), 1.991656485754395e-6) < 1e-13);
    assert!(rel(charge(&series, 0., 1.), 7.841167266749587e-5) < 1e-13);

    // Parallel layers give twice the charge into four times the capacitance.
    let parallel = uniform(Wiring::Parallel, 0.012, 2e-7);
    assert!(rel(charge(&parallel, 1., 0.), 2. * charge(&series, 1., 0.)) < 1e-13);
    let open = |b: &Bender| {
        b.open_circuit_voltage(newtons(1.), Torque::default())
            .into_base()
    };
    assert!(rel(2. * open(&parallel), open(&series)) < 1e-13);
    assert!(open(&series) < 0.);
}

/// The charge per tip force is the displacement per volt, for the tapered beam too. The
/// displacement comes from the nonlinear solver at a small voltage.
#[test]
fn sensing_and_actuation_are_reciprocal() {
    for wiring in [Wiring::Series, Wiring::Parallel] {
        let bender = tapered(wiring);
        let v = 1e-3;
        let load = BeamLoad {
            drive: bender.drive(volts(v)),
            ..Default::default()
        };
        let shape = solve(bender.beam(), &load, &SolverConfig::default()).unwrap();
        let force = bender.short_circuit_charge(newtons(1.), Torque::default());
        assert!(rel(shape.tip_vertical().into_base() / v, force.into_base()) < 1e-9);
        let moment = bender.short_circuit_charge(Force::default(), Torque::from_base(1.));
        assert!(rel(shape.tip_slope().into_base() / v, moment.into_base()) < 1e-9);
        // The driven charge is that of the free capacitance.
        let q = bender.charge(&shape, volts(v)).into_base();
        assert!(rel(q / v, bender.free_capacitance().into_base()) < 1e-9);
    }
}

/// Charge and tip displacement at finite rotation derive from one potential, so
/// `dQ/dF` at constant voltage equals `dw/dV` at constant force.
#[test]
fn reciprocity_holds_at_large_deflection() {
    let bender = tapered(Wiring::Parallel);
    let config = SolverConfig {
        intervals: 400,
        load_steps: 100,
    };
    let state = |f: f64, v: f64| {
        let load = BeamLoad {
            tip_force: newtons(f),
            drive: bender.drive(volts(v)),
            ..Default::default()
        };
        let shape = solve(bender.beam(), &load, &config).unwrap();
        (
            bender.charge(&shape, volts(v)).into_base(),
            shape.tip_vertical().into_base(),
        )
    };
    // About half a radian at the tip.
    let (f, v, df, dv) = (20., 100., 0.02, 1.);
    let sensing = (state(f + df, v).0 - state(f - df, v).0) / (2. * df);
    let driving = (state(f, v + dv).1 - state(f, v - dv).1) / (2. * dv);
    assert!(rel(sensing, driving) < 1e-6, "{sensing:e} {driving:e}");
    let small = bender.short_circuit_charge(newtons(1.), Torque::default());
    assert!(sensing < 0.9 * small.into_base());
}

#[test]
fn permittivity_stiffens_the_layers() {
    let plain = beam(Taper::Uniform, Taper::Uniform);
    let bender = uniform(Wiring::Series, 0., 0.);
    let rigidity = |b: &Bimorph| b.section(0.3).flexural_rigidity.into_base();
    // Y b t^3 / 6 * k^2 / (1 - k^2) with k^2 = 0.1521.
    let k2 = 190e-12_f64.powi(2) * 66e9 / FREE_PERMITTIVITY;
    let extra = 66e9 * 31.8e-3 * 0.26e-3_f64.powi(3) / 6. * k2 / (1. - k2);
    let difference = rigidity(bender.beam()) - rigidity(&plain);
    assert!(rel(difference, extra) < 1e-12);
    let low = Permittivity::from_base(2e-9);
    assert_eq!(
        plain.with_permittivity(low).unwrap_err(),
        BeamError::Geometry
    );
}

#[test]
fn invalid_benders_are_rejected() {
    let beam = beam(Taper::Uniform, Taper::Uniform);
    let good = spec(Wiring::Series, 0., 0.);
    let light = BenderSpec {
        piezo_density: MassDensity::default(),
        ..good
    };
    let negative = spec(Wiring::Series, -1e-3, 0.);
    for bad in [light, negative] {
        assert_eq!(
            Bender::new(beam.clone(), bad).unwrap_err(),
            BenderError::Beam(BeamError::Geometry)
        );
    }
    let bender = Bender::new(beam, good).unwrap();
    assert!(matches!(
        bender.mode(0, quality(0.)),
        Err(BenderError::Port(_))
    ));
}
