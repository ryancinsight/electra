//! Track cross sections against references from unrelated methods.
use electra_ac::{Dimensionless, Frequency, Length};
use electra_board_field::{
    rail::Resistivity,
    trace::{Bar, SeriesLoop, ShuntSection, TraceError},
};

/// Values that `scripts/verify-trace-reference.py` recomputes.
const REFERENCES: &str = include_str!("fixtures/trace.csv");
const RHO: f64 = 1.7241e-8;
const TOP: Frequency = Frequency::from_base(1e8);

fn bar(bottom_um: f64, width_um: f64, thickness_um: f64) -> Bar {
    let [bottom, width, thickness] =
        [bottom_um, width_um, thickness_um].map(|um| Length::from_base(um * 1e-6));
    Bar {
        bottom,
        width,
        thickness,
    }
}

fn series(track: Bar, planes: &[Bar]) -> Result<SeriesLoop, TraceError> {
    SeriesLoop::new(track, planes, Resistivity::from_base(RHO), TOP)
}

fn relative(actual: f64, expected: f64) -> f64 {
    (actual / expected - 1.).abs()
}

#[test]
fn cross_sections_match_independent_field_solutions() {
    let mut rows = 0;
    // Consecutive loop rows sweep the frequency of one cross section.
    let mut solved: Option<([f64; 4], SeriesLoop)> = None;
    for line in REFERENCES.lines().skip(1) {
        let (kind, rest) = line.split_once(',').unwrap();
        let v: Vec<f64> = rest
            .split(',')
            .map(|f| f.parse().unwrap_or(f64::NAN))
            .collect();
        let (width, thickness, gap) = (v[0], v[1], v[2]);
        match kind {
            "loop" => {
                let key = [width, thickness, gap, v[3]];
                if solved.as_ref().is_none_or(|(at, _)| *at != key) {
                    let track = bar(thickness + gap, width, thickness);
                    solved = Some((key, series(track, &[bar(0., v[3], thickness)]).unwrap()));
                }
                let (_, route) = solved.as_ref().unwrap();
                let point = route.at(Frequency::from_base(v[4])).unwrap();
                assert!(
                    relative(point.resistance.into_base(), v[5]) < 3e-3,
                    "{line} {point:?}"
                );
                assert!(
                    relative(point.inductance.into_base(), v[6]) < 3e-3,
                    "{line} {point:?}"
                );
            }
            "microstrip" => {
                let track = bar(thickness + gap, width, thickness);
                let plane = bar(0., 100. * gap, thickness);
                let section =
                    ShuntSection::microstrip(track, plane, Dimensionless::from_base(v[3])).unwrap();
                let found = section.capacitance_per_length.into_base() / 8.854_187_818_8e-12;
                assert!(relative(found, v[5]) < 5e-4, "{line} {found}");
            }
            "stripline" => {
                // The exact solution puts the track midway between planes 1 mm apart.
                let track = bar(0.5 * (1000. - thickness), width, thickness);
                let [lower, upper] = [bar(-35., 1e5, 35.), bar(1000., 1e5, 35.)];
                let one = Dimensionless::from_base(1.);
                let section = ShuntSection::stripline(track, lower, upper, one).unwrap();
                let found = section.capacitance_per_length.into_base() / 8.854_187_818_8e-12;
                assert!(relative(found, v[5]) < 2e-5, "{line} {found}");
            }
            _ => panic!("unknown reference {line}"),
        }
        rows += 1;
    }
    assert_eq!(rows, 27);
}

#[test]
fn direct_current_fills_the_copper_and_fast_current_leaves_it() {
    let (track, plane) = (bar(235., 500., 35.), bar(0., 10_000., 35.));
    let route = series(track, &[plane]).unwrap();
    let direct = route.at(Frequency::default()).unwrap();
    let copper = RHO / (500e-6 * 35e-6) + RHO / (10_000e-6 * 35e-6);
    assert!(relative(direct.resistance.into_base(), copper) < 1e-12);
    let slow = route.at(Frequency::from_base(1e-3)).unwrap();
    assert!(relative(slow.inductance.into_base(), direct.inductance.into_base()) < 1e-9);
    // Resistance rises and inductance falls at every step, as for any passive R–L network.
    let points: Vec<_> = (0..=100)
        .map(|k| {
            route
                .at(Frequency::from_base(1e3 * 10_f64.powf(0.05 * f64::from(k))))
                .unwrap()
        })
        .collect();
    assert!(points.windows(2).all(|p| {
        p[1].resistance.into_base() > p[0].resistance.into_base()
            && p[1].inductance.into_base() < p[0].inductance.into_base()
    }));
    // At the skin limit the field inside the copper has the reactance of the resistance.
    let last = points[100];
    let inside = last.resistance.into_base() / (std::f64::consts::TAU * 1e8);
    let section = ShuntSection::microstrip(track, plane, Dimensionless::from_base(4.3)).unwrap();
    let outside = section.external_inductance_per_length.into_base();
    assert!(relative(last.inductance.into_base() - inside, outside) < 5e-3);
    assert_eq!(route.at(Frequency::from_base(1.01e8)), None);
    assert_eq!(route.at(Frequency::from_base(-1.)), None);
}

#[test]
fn two_planes_share_the_return_current() {
    let track = bar(235., 200., 35.);
    let [lower, upper] = [bar(0., 4_000., 35.), bar(470., 4_000., 35.)];
    let both = series(track, &[lower, upper]).unwrap();
    let one = series(track, &[lower]).unwrap();
    for hertz in [0., 1e6, 1e8] {
        let [both, one] = [&both, &one].map(|r| r.at(Frequency::from_base(hertz)).unwrap());
        assert!(both.resistance.into_base() < one.resistance.into_base());
        assert!(both.inductance.into_base() < one.inductance.into_base());
    }
    let direct = both
        .at(Frequency::default())
        .unwrap()
        .resistance
        .into_base();
    let copper = RHO / (200e-6 * 35e-6) + RHO / (8_000e-6 * 35e-6);
    assert!(relative(direct, copper) < 1e-12);
}

#[test]
fn a_route_becomes_a_passive_line_with_the_expected_impedance() {
    let (track, plane) = (bar(235., 380., 35.), bar(0., 10_000., 35.));
    let section = ShuntSection::microstrip(track, plane, Dimensionless::from_base(4.3)).unwrap();
    let impedance = section.characteristic_impedance();
    // Extrapolated finite volumes, from the functions of the reference script.
    assert!(
        relative(impedance.into_base(), 48.4578) < 5e-4,
        "{impedance:?}"
    );
    assert!(
        relative(section.filling.into_base(), 0.8749) < 1e-3,
        "{section:?}"
    );
    let route = series(track, &[plane]).unwrap();
    let (length, loss) = (Length::from_base(0.1), Dimensionless::from_base(0.02));
    for hertz in [1e4, 1e6, 1e8] {
        let frequency = Frequency::from_base(hertz);
        let line = section.line(&route, loss, length, frequency).unwrap();
        let port = line.at(frequency, impedance).unwrap();
        assert!(port.maximum_gain() < 1., "{hertz} {port:?}");
    }
    let delay = section.delay(length).into_base();
    assert!(relative(delay, 5.919_8e-10) < 5e-4, "{delay}");
}

#[test]
fn rejects_impossible_cross_sections() {
    let (track, plane) = (bar(235., 500., 35.), bar(0., 10_000., 35.));
    assert_eq!(series(track, &[]).unwrap_err(), TraceError::Geometry);
    assert_eq!(
        series(track, &[bar(0., 0., 35.)]).unwrap_err(),
        TraceError::Geometry
    );
    assert_eq!(
        series(track, &[bar(200., 1_000., 35.)]).unwrap_err(),
        TraceError::Overlap
    );
    let nearly = series(track, &[bar(199.999, 1_000., 35.)]).unwrap();
    assert!(nearly.at(Frequency::default()).is_some());
    let fast = Frequency::from_base(1e15);
    let rho = Resistivity::from_base(RHO);
    assert_eq!(
        SeriesLoop::new(track, &[plane], rho, fast).unwrap_err(),
        TraceError::Resolution
    );
    let substrate = |relative| {
        ShuntSection::microstrip(track, plane, Dimensionless::from_base(relative)).map(|_| ())
    };
    assert_eq!(substrate(0.9), Err(TraceError::Geometry));
    assert_eq!(substrate(f64::NAN), Err(TraceError::Geometry));
    assert_eq!(
        ShuntSection::microstrip(plane, track, Dimensionless::from_base(4.3)).unwrap_err(),
        TraceError::Overlap
    );
}
