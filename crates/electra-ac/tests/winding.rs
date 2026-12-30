//! Winding losses against finite elements, layer solutions and each other.
use aequitas::systems::si::{constants::VACUUM_PERMEABILITY, quantities::ElectricalConductivity};
use electra_ac::{
    Complex64, ElectricalImpedance, Frequency, Inductance, Length,
    conductor::{ConductorError, Metal, RoundWire},
    magnetics::winding::{
        FoilSpec, FoilWinding, LitzSpec, LitzWinding, SeriesWinding, Winding, WindingError,
        WireLayers, WireWinding,
    },
};
use std::f64::consts::PI;

const SIGMA: f64 = 5.8e7;

fn copper() -> Metal {
    Metal::new(ElectricalConductivity::from_base(SIGMA)).unwrap()
}
fn m(v: f64) -> Length {
    Length::from_base(v)
}
fn at(winding: &impl Winding, hz: f64) -> Complex64 {
    let z = winding.impedance(Frequency::from_base(hz));
    z.unwrap().into_base()
}
fn error(actual: Complex64, re: f64, im: f64) -> f64 {
    (actual.re / re - 1.).abs().max((actual.im / im - 1.).abs())
}
/// Frequency at which the skin depth is `depth`.
fn at_depth(depth: f64) -> f64 {
    (PI * VACUUM_PERMEABILITY.into_base() * SIGMA * depth * depth).recip()
}

/// Turn pitch, layer pitch and skin depth over the wire diameter, layers and
/// staggering, then resistance and reactance over the DC resistance.
///
/// The references are quadratic finite elements on half a period with about 20,000
/// nodes: the diffusion equation in each wire with its net current, no field below
/// and `p I / s` above two empty layer pitches. Halving the mesh moves them by less
/// than 2e-5 where not noted.
#[test]
fn round_wires_match_finite_elements() {
    let cases = [
        (
            [1.1, 1.1, 0.25],
            (1, false),
            [3.177633688533672, 5.9157226239695175],
        ),
        (
            [1.1, 1.05, 0.25],
            (3, true),
            [20.79063764273569, 35.5015882654139],
        ),
        (
            [1.1, 1.2, 1. / 6.],
            (4, false),
            [53.92113704976159, 146.74567588571287],
        ),
        (
            [2., 1.1, 0.3],
            (2, true),
            [3.805136424885279, 10.872485511178795],
        ),
    ];
    let d = 0.4e-3;
    for ([s, h, depth], (layers, staggered), [r, x]) in cases {
        let winding = WireWinding::new(
            RoundWire::new(m(0.5 * d), copper()).unwrap(),
            WireLayers {
                layers,
                turns_per_layer: 12,
                turn_length: m(0.06),
                turn_pitch: m(s * d),
                layer_pitch: m(h * d),
                staggered,
            },
        )
        .unwrap();
        let dc = at(&winding, 0.);
        let turns = 12. * f64::from(layers);
        let expected = turns * 0.06 / (PI * 0.25 * d * d * SIGMA);
        assert!((dc.re / expected - 1.).abs() < 1e-14 && dc.im == 0.);
        let z = at(&winding, at_depth(depth * d)) / dc.re;
        assert!(error(z, r, x) < 2e-5, "{layers} layers: {z:?} for {r} {x}");
    }
}

/// Eight multipoles per wire are enough for the stated accuracy.
#[test]
fn multipoles_converge() {
    let layout = |pitch: f64| WireLayers {
        layers: 4,
        turns_per_layer: 10,
        turn_length: m(0.05),
        turn_pitch: m(pitch * 0.5e-3),
        layer_pitch: m(pitch * 0.5e-3),
        staggered: false,
    };
    let wire = RoundWire::new(m(0.25e-3), copper()).unwrap();
    for (pitch, ratio, limit) in [
        (1.1, 4., 2e-8),
        (1.1, 30., 2e-4),
        (1.05, 30., 1.3e-3),
        (1.4, 30., 1e-7),
    ] {
        let usual = WireWinding::new(wire, layout(pitch)).unwrap();
        let fine = WireWinding::<16>::with_orders(wire, layout(pitch)).unwrap();
        let hz = at_depth(0.5e-3 / ratio);
        let (a, b) = (at(&usual, hz).re, at(&fine, hz).re);
        assert!((a / b - 1.).abs() < limit, "{pitch} {ratio}: {a} {b}");
    }
}

/// A staggered winding with a wide turn pitch falls apart into columns of every second
/// layer. The search for negligible coupling must not stop at the empty layer between.
#[test]
fn sparse_staggered_layers_couple_across_the_next_one() {
    let wire = RoundWire::new(m(0.25e-3), copper()).unwrap();
    let layout = |layers, layer_pitch, staggered| WireLayers {
        layers,
        turns_per_layer: 10,
        turn_length: m(0.05),
        turn_pitch: m(1e6),
        layer_pitch: m(layer_pitch),
        staggered,
    };
    let hz = at_depth(0.1e-3);
    let staggered = WireWinding::new(wire, layout(4, 0.3e-3, true)).unwrap();
    let column = WireWinding::new(wire, layout(2, 0.6e-3, false)).unwrap();
    let (a, b) = (at(&staggered, hz).re, at(&column, hz).re);
    assert!((a / (2. * b) - 1.).abs() < 1e-12, "{a} {b}");
    let single = WireWinding::new(wire, layout(1, 0.6e-3, false)).unwrap();
    assert!(b > 2.02 * at(&single, hz).re);
}

/// At low frequency the loss is that of each wire in the mean field of the others.
/// The leakage tends to that of a linear field over many layers.
#[test]
fn low_frequency_limits() {
    let wire = RoundWire::new(m(0.1e-3), copper()).unwrap();
    let layout = WireLayers {
        layers: 5,
        turns_per_layer: 7,
        turn_length: m(0.05),
        turn_pitch: m(0.25e-3),
        layer_pitch: m(0.3e-3),
        staggered: false,
    };
    let hz = 5e3;
    let z = at(&WireWinding::new(wire, layout).unwrap(), hz);
    let skin = wire.impedance(Frequency::from_base(hz)).unwrap();
    let eddy = wire.transverse(Frequency::from_base(hz)).unwrap();
    // Sum of (m - 1/2)^2 over five layers is 41.25.
    let field = 41.25 / 0.25e-3_f64.powi(2);
    let expected = (skin.into_base().re * 5. + eddy.into_base().re * field) * 7. * 0.05;
    // The neighbours' distortion of the field is of the order (radius / depth)^4.
    assert!((z.re / expected - 1.).abs() < 1e-5, "{z:?} {expected}");

    let layers = 40;
    let tall = WireWinding::new(wire, WireLayers { layers, ..layout }).unwrap();
    let count = f64::from(layers) * 7.;
    let linear =
        VACUUM_PERMEABILITY.into_base() * count * count * 0.05 * 40. * 0.3e-3 / (3. * 7. * 0.25e-3);
    let leakage = at(&tall, 10.).im / (2. * PI * 10.);
    assert!((leakage / linear - 1.).abs() < 1e-3, "{leakage} {linear}");
}

/// Layers, foil thickness, layer pitch and frequency, then impedance from mpmath with
/// 40 digits: each foil between its two surface fields and the gaps between them.
#[test]
fn foils_match_layer_by_layer_solutions() {
    let cases = [
        (
            (1, 0.1e-3, 0.15e-3, 1e5),
            [0.00043303927108005215, 0.00011505795790298632],
        ),
        (
            (5, 0.1e-3, 0.15e-3, 1e5),
            [0.0024658770748973513, 0.01240504578836522],
        ),
        (
            (5, 0.1e-3, 0.15e-3, 10.),
            [0.002155172416906731, 1.2419252202921992e-6],
        ),
        (
            (4, 0.1e-3, 0.1e-3, 2e7),
            [0.12798118384714688, 0.12823057222978468],
        ),
    ];
    for ((layers, thickness, pitch, hz), [r, x]) in cases {
        let winding = FoilWinding::new(
            copper(),
            FoilSpec {
                layers,
                turn_length: m(0.05),
                breadth: m(0.02),
                thickness: m(thickness),
                layer_pitch: m(pitch),
            },
        )
        .unwrap();
        let z = at(&winding, hz);
        assert!(error(z, r, x) < 1e-13, "{layers} at {hz} Hz: {z:?}");
    }
}

/// The same solution for three foils with a relative permeability of 100.
#[test]
fn magnetic_foils_match_layer_by_layer_solutions() {
    let metal = Metal::magnetic(
        ElectricalConductivity::from_base(SIGMA),
        VACUUM_PERMEABILITY * 100.,
    )
    .unwrap();
    let winding = FoilWinding::new(
        metal,
        FoilSpec {
            layers: 3,
            turn_length: m(0.05),
            breadth: m(0.02),
            thickness: m(0.1e-3),
            layer_pitch: m(0.15e-3),
        },
    )
    .unwrap();
    let z = at(&winding, 1e4);
    assert!(
        error(z, 0.006770636220995986, 0.015370472604349563) < 1e-13,
        "{z:?}"
    );
}

/// The impedance of a foil is smooth where the kernel changes its formula.
#[test]
fn foil_formulas_agree_at_three_skin_depths() {
    let winding = FoilWinding::new(
        copper(),
        FoilSpec {
            layers: 3,
            turn_length: m(0.05),
            breadth: m(0.02),
            thickness: m(0.2e-3),
            layer_pitch: m(0.2e-3),
        },
    )
    .unwrap();
    let hz = at_depth(0.2e-3 / 3.);
    let (below, above) = (
        at(&winding, hz * (1. - 1e-12)),
        at(&winding, hz * (1. + 1e-12)),
    );
    assert!((below - above).norm() < 1e-11 * below.norm());
}

/// Twelve layers of strands, once solved one by one and once homogenized.
#[test]
fn litz_matches_the_solution_of_every_strand() {
    let a = 0.05e-3;
    let strand = RoundWire::new(m(a), copper()).unwrap();
    for (pitch, ratio) in [(1.25, 1.), (1.25, 2.), (1.25, 3.), (1.6, 3.)] {
        let pitch = pitch * 2. * a;
        let layers = WireLayers {
            layers: 12,
            turns_per_layer: 40,
            turn_length: m(0.05),
            turn_pitch: m(pitch),
            layer_pitch: m(pitch),
            staggered: false,
        };
        let every = WireWinding::new(strand, layers).unwrap();
        let litz = LitzWinding::new(
            strand,
            LitzSpec {
                strands: 48,
                turns: 10,
                turn_length: m(0.05),
                breadth: m(40. * pitch),
                height: m(12. * pitch),
            },
        )
        .unwrap();
        let hz = at_depth(2. * a / ratio);
        // Forty-eight strands in series against the same strands in parallel.
        let (a, b) = (at(&litz, hz), at(&every, hz) / (48. * 48.));
        assert!((a.re / b.re - 1.).abs() < 3e-3, "{a:?} {b:?}");
        assert!((a.im / b.im - 1.).abs() < 3e-3, "{a:?} {b:?}");
    }
}

#[test]
fn invalid_windings_are_rejected() {
    let wire = RoundWire::new(m(0.1e-3), copper()).unwrap();
    let layout = WireLayers {
        layers: 2,
        turns_per_layer: 7,
        turn_length: m(0.05),
        turn_pitch: m(0.25e-3),
        layer_pitch: m(0.3e-3),
        staggered: false,
    };
    let fails = |layout| WireWinding::new(wire, layout).unwrap_err();
    assert_eq!(
        fails(WireLayers {
            layers: 0,
            ..layout
        }),
        WindingError::Layout
    );
    let tight = |s, h, staggered| WireLayers {
        turn_pitch: m(s),
        layer_pitch: m(h),
        staggered,
        ..layout
    };
    assert_eq!(fails(tight(0.2e-3, 0.3e-3, false)), WindingError::Overlap);
    assert_eq!(fails(tight(0.21e-3, 0.18e-3, false)), WindingError::Overlap);
    // The same layers fit when they lie in the grooves.
    assert!(WireWinding::new(wire, tight(0.21e-3, 0.18e-3, true)).is_ok());
    assert_eq!(
        SeriesWinding::new(ElectricalImpedance::from_base(-1.), Inductance::default()).unwrap_err(),
        WindingError::Series
    );
    let foil = FoilSpec {
        layers: 2,
        turn_length: m(0.05),
        breadth: m(0.02),
        thickness: m(0.2e-3),
        layer_pitch: m(0.1e-3),
    };
    assert_eq!(
        FoilWinding::new(copper(), foil).unwrap_err(),
        WindingError::Overlap
    );
    let litz = LitzSpec {
        strands: 100,
        turns: 10,
        turn_length: m(0.05),
        breadth: m(0.005),
        height: m(0.005),
    };
    assert_eq!(
        LitzWinding::new(wire, litz).unwrap_err(),
        WindingError::Overlap
    );
    let winding = WireWinding::new(wire, layout).unwrap();
    assert_eq!(
        winding.impedance(Frequency::from_base(-1.)).unwrap_err(),
        WindingError::Conductor(ConductorError::Frequency)
    );
}

#[test]
fn litz_winding_rejects_extreme_dimensions_that_would_form_nan_fill() {
    let huge_wire = RoundWire::new(m(1e200), copper()).unwrap();
    let huge_overlap = LitzWinding::new(
        huge_wire,
        LitzSpec {
            strands: 1,
            turns: 1,
            turn_length: m(1.0),
            breadth: m(1e200),
            height: m(1e200),
        },
    );
    assert!(matches!(
        huge_overlap,
        Err(WindingError::Overlap | WindingError::Layout)
    ));

    let tiny_wire = RoundWire::new(m(1e-200), copper()).unwrap();
    let tiny_overlap = LitzWinding::new(
        tiny_wire,
        LitzSpec {
            strands: 1,
            turns: 1,
            turn_length: m(1.0),
            breadth: m(1e-200),
            height: m(1e-200),
        },
    );
    assert_eq!(tiny_overlap.unwrap_err(), WindingError::Overlap);
}
