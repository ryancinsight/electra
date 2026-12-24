//! Closed-form qualification of switched linear modes and their periodic states.
use electra_circuit::{
    ElectricPotential, ElectricalImpedance,
    transient::{
        Capacitance, LinearMode, ModeError, Periodicity, RcDriver, SeriesRc, SeriesRl, Time,
    },
};

fn seconds(t: f64) -> Time {
    Time::from_base(t)
}
fn close(actual: f64, expected: f64, relative: f64) {
    assert!(
        (actual - expected).abs() <= relative * expected.abs().max(f64::MIN_POSITIVE),
        "{actual:e} against {expected:e}"
    );
}

/// Parallel LC with a shunt resistance. State: node voltage, inductor current.
fn tank(l: f64, c: f64, r: f64) -> LinearMode<2> {
    LinearMode::new([[-1. / (r * c), -1. / c], [1. / l, 0.]], [0., 0.]).unwrap()
}

#[test]
fn damped_ring_matches_the_closed_form_over_many_cycles() {
    let (l, c, r) = (7.7e-6_f64, 352e-12_f64, 5e3_f64);
    let alpha = 1. / (2. * r * c);
    let wd = (1. / (l * c) - alpha * alpha).sqrt();
    let mode = tank(l, c, r);
    for t in [1e-12, 1e-9, 50e-9, 327e-9, 10e-6] {
        let [v, i] = mode.over(seconds(t)).unwrap().apply(&[100., 0.]).unwrap();
        let decay = (-alpha * t).exp();
        let expected_v = 100. * decay * ((wd * t).cos() - alpha / wd * (wd * t).sin());
        let expected_i = 100. / (wd * l) * decay * (wd * t).sin();
        assert!((v - expected_v).abs() < 1e-10, "{t}: {v} {expected_v}");
        assert!((i - expected_i).abs() < 1e-12, "{t}: {i} {expected_i}");
    }
}

#[test]
fn splitting_an_interval_changes_nothing_but_rounding() {
    let mode = LinearMode::new([[-3e8, -2.8e9], [1.3e5, -4e5]], [3e10, 2.]).unwrap();
    let whole = mode.over(seconds(1e-6)).unwrap();
    let part = mode.over(seconds(1e-8)).unwrap();
    let mut split = part;
    for _ in 1..100 {
        split = split.then(&part);
    }
    let start = [17., -0.4];
    let (a, b) = (whole.apply(&start).unwrap(), split.apply(&start).unwrap());
    close(a[0], b[0], 1e-11);
    close(a[1], b[1], 1e-11);
}

#[test]
fn square_wave_rc_reaches_the_analytic_periodic_state() {
    let (tau, half, v) = (2e-6_f64, 3e-6_f64, 5.);
    let high = LinearMode::new([[-1. / tau]], [v / tau]).unwrap();
    let low = LinearMode::new([[-1. / tau]], [-v / tau]).unwrap();
    let expected = -v * (half / (2. * tau)).tanh();
    let up = high.over(seconds(half)).unwrap();
    let [x] = up.periodic_state(Periodicity::HalfWave).unwrap();
    close(x, expected, 1e-14);
    let [y] = up
        .then(&low.over(seconds(half)).unwrap())
        .periodic_state(Periodicity::Full)
        .unwrap();
    close(y, expected, 1e-14);
}

#[test]
fn source_energy_equals_dissipation_in_a_periodic_series_rlc() {
    // State: capacitor voltage, inductor current. Drive: +V for half a period, then -V.
    let (r, l, c, v) = (50., 10e-6, 1e-9, 12.);
    let mode = LinearMode::new([[0., 1. / c], [-1. / l, -r / l]], [0., v / l]).unwrap();
    let half = seconds(0.7e-6);
    let map = mode.over(half).unwrap();
    let start = map.periodic_state(Periodicity::HalfWave).unwrap();
    let end = map.apply(&start).unwrap();
    close(end[0], -start[0], 1e-12);
    close(end[1], -start[1], 1e-12);
    // The source charge over the half period is the change of capacitor charge.
    let supplied = v * c * (end[0] - start[0]);
    let dissipated = r * mode.square_integral(&start, &[0., 1.], 0., half).unwrap();
    close(dissipated, supplied, 1e-11);
}

#[test]
fn square_integral_includes_the_offset_and_matches_an_rc_charge() {
    // Current (V - v)/R into C from rest. Energy lost is C V^2 / 2 for long times.
    let (r, c, v) = (13., 352e-12, 100.);
    let mode = LinearMode::new([[-1. / (r * c)]], [v / (r * c)]).unwrap();
    let t = 1.7 * r * c;
    let lost = r * mode
        .square_integral(&[0.], &[-1. / r], v / r, seconds(t))
        .unwrap();
    close(lost, 0.5 * c * v * v * -(-2. * 1.7_f64).exp_m1(), 1e-12);
    let settled = r * mode
        .square_integral(&[0.], &[-1. / r], v / r, seconds(1e-3))
        .unwrap();
    close(settled, 0.5 * c * v * v, 1e-11);
}

#[test]
fn invalid_data_and_conserved_states_are_errors() {
    assert_eq!(
        LinearMode::new([[f64::NAN]], [0.]).unwrap_err(),
        ModeError::Input
    );
    let mode = LinearMode::new([[-1.]], [0.]).unwrap();
    assert_eq!(mode.over(seconds(-1.)).unwrap_err(), ModeError::Interval);
    assert_eq!(mode.over(seconds(1e300)).unwrap_err(), ModeError::Interval);
    // A capacitor with no path keeps any voltage, so no unique full-period state exists.
    let isolated = LinearMode::new([[0.]], [0.]).unwrap();
    assert_eq!(
        isolated
            .over(seconds(1.))
            .unwrap()
            .periodic_state(Periodicity::Full)
            .unwrap_err(),
        ModeError::Singular
    );
}

#[test]
fn rc_driver_output_does_not_depend_on_observation_cadence() {
    let volts = ElectricPotential::from_base;
    let exact = -(-1_f64).exp_m1();
    for n in [1_u32, 2, 10, 1000] {
        let rc = SeriesRc::new(
            ElectricalImpedance::from_base(1e3),
            Capacitance::from_base(1e-9),
        )
        .unwrap();
        let mut driver = RcDriver::new(rc, volts(0.), volts(1.)).unwrap();
        let mut v = volts(0.);
        for k in 1..=n {
            v = driver
                .update(seconds(1e-6 * f64::from(k) / f64::from(n)), volts(1.))
                .unwrap();
        }
        close(v.into_base(), exact, 1e-12);
    }
}

#[test]
fn rl_relaxation_settles_and_spans_the_full_range() {
    let rl = SeriesRl::new(
        ElectricalImpedance::from_base(4.),
        electra_circuit::transient::Inductance::from_base(2.),
    )
    .unwrap();
    let start = electra_circuit::ElectricCurrent::from_base(1.);
    let drive = ElectricPotential::from_base(-8.);
    close(
        rl.relax(start, drive, seconds(0.5)).unwrap().into_base(),
        -2. + 3. * (-1_f64).exp(),
        1e-14,
    );
    assert_eq!(
        rl.relax(start, drive, seconds(f64::MAX))
            .unwrap()
            .into_base(),
        -2.
    );
}

#[test]
fn floating_networks_with_rounding_have_no_unique_periodic_state() {
    // Three capacitors joined by resistors but not to ground: the common
    // voltage is conserved, whatever current is injected.
    let (c1, c2, c3) = (100e-12, 220e-12, 470e-12);
    let (g2, g3) = (1. / 10., 1. / 33.);
    let a = [
        [-(g2 + g3) / c1, g2 / c1, g3 / c1],
        [g2 / c2, -g2 / c2, 0.],
        [g3 / c3, 0., -g3 / c3],
    ];
    for b in [[1e7, 0., 0.], [0.; 3]] {
        let map = LinearMode::new(a, b).unwrap().over(seconds(1e-6)).unwrap();
        for map in [map, map.then(&map)] {
            assert_eq!(
                map.periodic_state(Periodicity::Full).unwrap_err(),
                ModeError::Singular
            );
        }
    }
    // A 1 Mohm leak at the first node makes the state unique: V = I R.
    let mut leaky = a;
    leaky[0][0] -= 1e-6 / c1;
    let state = LinearMode::new(leaky, [1e-3 / c1, 0., 0.])
        .unwrap()
        .over(seconds(1e-6))
        .unwrap()
        .periodic_state(Periodicity::Full)
        .unwrap();
    for v in state {
        close(v, 1e3, 1e-6);
    }
}

#[test]
fn small_ripple_and_long_holds_keep_their_energy() {
    // 10 ohm and 100 pF from a 100 V source, started just below equilibrium.
    let (r, c, v) = (10., 100e-12, 100.);
    let mode = LinearMode::new([[-1. / (r * c)]], [v / (r * c)]).unwrap();
    for gap in [100., 1., 1e-3, 1e-6] {
        let start = v - gap;
        // The representable gap differs from the requested one by rounding.
        let gap: f64 = v - start;
        for hold in [1e-3, 1.] {
            let lost = r * mode
                .square_integral(&[start], &[-1. / r], v / r, seconds(hold))
                .unwrap();
            close(lost, 0.5 * c * gap * gap, 1e-6);
        }
    }
}

#[test]
fn one_way_states_do_not_hide_a_valid_periodic_state() {
    // A tank held at 100 V through 1 ohm for 200 ns, then released for 50 ns.
    // State: node voltage, tank current, an unused branch current and its
    // capacitor voltage, and the source charge. The last three couple one way.
    let (c, l) = (352e-12, 7.7e-6);
    let mode = |g: f64| {
        LinearMode::new(
            [
                [-g / c, -1. / c, -1. / c, 0., 0.],
                [1. / l, 0., 0., 0., 0.],
                [0.; 5],
                [0., 0., 1e12, 0., 0.],
                [-g, 0., 0., 0., 0.],
            ],
            [g * 100. / c, 0., 0., 0., g * 100.],
        )
        .unwrap()
    };
    for ohms in [1e-3_f64, 1., 10.] {
        let map = mode(ohms.recip())
            .over(seconds(200e-9))
            .unwrap()
            .then(&mode(0.).over(seconds(50e-9)).unwrap());
        let start = map.periodic_state(Periodicity::HalfWave).unwrap();
        let end = map.apply(&start).unwrap();
        close(end[0], -start[0], 1e-9);
        close(end[1], -start[1], 1e-9);
        assert_eq!(start[2], 0.);
        // The lossless limit of the release current is V t / 2 L.
        if ohms < 0.01 {
            close(-start[1], 100. * 200e-9 / (2. * l), 1e-3);
        }
    }
}

#[test]
fn crossing_finds_the_half_cycle_of_a_damped_ring() {
    let (l, c, r) = (2.2e-6_f64, 352e-12_f64, 5e3_f64);
    let alpha = 1. / (2. * r * c);
    let wd = (1. / (l * c) - alpha * alpha).sqrt();
    let mode = tank(l, c, r);
    // The current starts at zero, rises and returns to zero after half a ring.
    let t = mode
        .crossing(&[100., 0.], &[0., 1.], 0., seconds(1e-6))
        .unwrap()
        .unwrap();
    close(t.into_base(), std::f64::consts::PI / wd, 1e-13);
    // The same event inside a long horizon, and none inside a short one.
    let long = mode
        .crossing(&[100., 0.], &[0., 1.], 0., seconds(50e-6))
        .unwrap()
        .unwrap();
    close(long.into_base(), t.into_base(), 1e-12);
    let short = mode.crossing(&[100., 0.], &[0., 1.], 0., seconds(80e-9));
    assert!(short.unwrap().is_none());
}

#[test]
fn crossing_follows_a_dip_that_touches_the_level() {
    // cos(w t) + 1 - e dips below zero only for |w t - pi| < sqrt(2 e).
    let w = 1e7_f64;
    let mode = LinearMode::new([[0., -w], [w, 0.]], [0., 0.]).unwrap();
    let e = 1e-6_f64;
    let t = mode
        .crossing(&[1., 0.], &[1., 0.], 1. - e, seconds(1e-6))
        .unwrap()
        .unwrap()
        .into_base();
    close(w * t, (e - 1.).acos(), 1e-9);
    let above = mode.crossing(&[1., 0.], &[1., 0.], 1. + e, seconds(1e-6));
    assert!(above.unwrap().is_none());
}

#[test]
fn crossing_handles_starts_at_zero_and_rejects_bad_input() {
    // x' = 1 - 2e6 t: leaves zero, returns at 1 us. State: x, slope.
    let mode = LinearMode::new([[0., 1.], [0., 0.]], [0., -2e6]).unwrap();
    for horizon in [1.5e-6, 30e-6] {
        let t = mode.crossing(&[0., 1.], &[1., 0.], 0., seconds(horizon));
        close(t.unwrap().unwrap().into_base(), 1e-6, 1e-12);
    }
    // A resting output never leaves zero.
    let rest = tank(1e-6, 1e-9, 1e3).crossing(&[0., 0.], &[1., 0.], 0., seconds(1e-6));
    assert!(rest.unwrap().is_none());
    let bad = mode.crossing(&[f64::NAN, 1.], &[1., 0.], 0., seconds(1e-6));
    assert_eq!(bad.unwrap_err(), ModeError::Input);
    let back = mode.crossing(&[0., 1.], &[1., 0.], 0., seconds(-1.));
    assert_eq!(back.unwrap_err(), ModeError::Interval);
}

#[test]
fn rounding_at_rest_is_not_a_crossing() {
    // Each start sits on the level, settles to it or restarts at a returned event.
    let (l, c, r) = (2.2e-6_f64, 352e-12_f64, 5e3_f64);
    let ring = tank(l, c, r);
    let k = 1. / (3.3e3 * 1.1e-9);
    for n in 1..1000 {
        let v = f64::from(n) * 0.1;
        let peak = ring.crossing(&[v, -v / r], &[1., 0.], -v, seconds(200e-9));
        assert!(peak.unwrap().is_none(), "{v}");
        let rc = LinearMode::new([[-k]], [k * v]).unwrap();
        for start in [v, 0.] {
            let rest = rc.crossing(&[start], &[1.], -v, seconds(1e-3));
            assert!(rest.unwrap().is_none(), "{v} from {start}");
        }
        let level = 0.1 * v;
        let find = |x: &[f64; 2]| {
            let t = ring.crossing(x, &[1., 0.], -level, seconds(1e-6)).unwrap();
            t.unwrap()
        };
        let first = find(&[100., 0.]);
        let there = ring.over(first).unwrap().apply(&[100., 0.]).unwrap();
        // The next event is the return of the ring half a cycle later.
        assert!(find(&there).into_base() > 50e-9, "{level}");
    }
}

#[test]
fn crossing_resolves_high_order_starts_and_close_roots() {
    // y = t^2/2 - 1e6 t^3/6 leaves zero without slope and returns at 3 us.
    let chain = |jerk: f64| {
        LinearMode::new([[0., 1., 0.], [0., 0., 1.], [0., 0., 0.]], [0., 0., jerk]).unwrap()
    };
    let t = chain(-1e6).crossing(&[0., 0., 1.], &[1., 0., 0.], 0., seconds(10e-6));
    close(t.unwrap().unwrap().into_base(), 3e-6, 1e-9);
    // y = t^3 - 0.35 t^2 + 0.035 t - 0.001 has roots 0.05, 0.1 and 0.2.
    let t = chain(6.).crossing(&[-0.001, 0.035, -0.7], &[1., 0., 0.], 0., seconds(0.22));
    close(t.unwrap().unwrap().into_base(), 0.05, 1e-9);
}

#[test]
fn crossing_respects_its_horizon_and_range() {
    let mode = LinearMode::new([[0., 1.], [0., 0.]], [0., -2e6]).unwrap();
    let none = mode.crossing(&[0., 1.], &[1., 0.], 0., seconds(0.));
    assert!(none.unwrap().is_none());
    let decay = LinearMode::new([[-1e6, 0.], [0., -1e6]], [0., 0.]).unwrap();
    let huge = decay.crossing(&[1e200, 1e200], &[1e200, -1e200], 0., seconds(1e-6));
    assert_eq!(huge.unwrap_err(), ModeError::Range);
    for k in 1..400 {
        let end = seconds(f64::from(k) * 3.7e-9);
        let hit = tank(2.2e-6, 352e-12, 5e3).crossing(&[100., 0.], &[1., 0.], 0., end);
        if let Some(t) = hit.unwrap() {
            assert!(t.into_base() <= end.into_base());
        }
    }
}

#[test]
fn a_lossless_mode_may_touch_the_level_for_many_cycles() {
    for (w, side) in [(1e7, -1.), (1.3e7, 1.), (3.7e6, -1.)] {
        let mode = LinearMode::new([[0., -w], [w, 0.]], [0., 0.]).unwrap();
        let horizon = seconds(2e4 * std::f64::consts::TAU / w);
        let touch = mode.crossing(&[1., 0.], &[side, 0.], 1., horizon);
        assert!(touch.unwrap().is_none(), "{w}");
    }
}

/// A floating RC pattern whose common voltage is conserved up to rounding.
fn drifting(split: Option<f64>) -> Result<[f64; 3], ModeError> {
    let b = [2751.3174596125286, 0., 0.];
    let modes = [
        (
            4.55977540782385e-06,
            [
                [-32794661.923733626, 32794661.923733626, 0.],
                [12943789.34501601, -12956289.167385543, 12499.822369533647],
                [0., 426802203.9928283, -426802203.9928283],
            ],
        ),
        (
            2.2987134483286346e-06,
            [
                [-410737865.1983074, 410737865.1983074, 0.],
                [162114932.47018042, -162115032.08314487, 99.61296444678128],
                [0., 3401250.955035106, -3401250.955035106],
            ],
        ),
    ];
    let mut maps = Vec::new();
    for (t, a) in modes {
        let mode = LinearMode::new(a, b)?;
        match split {
            None => maps.push(mode.over(seconds(t))?),
            Some(part) => {
                maps.push(mode.over(seconds(part * t))?);
                maps.push(mode.over(seconds(t - part * t))?);
            }
        }
    }
    let first = maps.remove(0);
    maps.iter()
        .fold(first, |all, next| all.then(next))
        .periodic_state(Periodicity::Full)
}

#[test]
fn split_intervals_expose_a_state_made_of_rounding() {
    // The documented test of a pattern close to the rounding level. Either the
    // pattern is rejected, or a split changes its state by more than rounding.
    if let (Ok(whole), Ok(split)) = (drifting(None), drifting(Some(0.375))) {
        assert!((whole[0] - split[0]).abs() > 1e-3 * whole[0].abs());
    }
}
