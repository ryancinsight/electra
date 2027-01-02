//! Synthetic production and drift tests. These are deterministic stress
//! fixtures. Their pass counts do not estimate a manufacturer's yield.
use electra_ac::{
    Capacitance, Complex64, Dimensionless, ElectricCurrent, ElectricPotential, ElectricalImpedance,
    Frequency, Inductance, Power, TemperatureDifference, Time,
    matching::{
        AdaptiveBank, BandPass, MatchElement, MatchingNetwork,
        control::{Action, Controller, Corner, Limits, Policy},
    },
};
use std::f64::consts::TAU;

const FREQUENCIES: [f64; 4] = [220e3, 1e6, 2e6, 4e6];
const TRIM: [f64; 5] = [0.92, 0.96, 1., 1.04, 1.08];
// A tapped inductor and series blocking capacitor.
struct SeriesLc;
type Bank = AdaptiveBank<SeriesLc, BandPass, 2, 5>;

fn limits() -> Limits {
    Limits {
        reflection: Dimensionless::from_base(0.10),
        input_current: ElectricCurrent::from_base(0.11),
        load_voltage: ElectricPotential::from_base(28.),
        network_loss: Power::from_base(0.060),
        delivered_floor: Power::from_base(0.420),
    }
}

fn corner(f: Frequency, ratio: f64, reactance: ElectricalImpedance) -> Corner {
    Corner {
        frequency: Frequency::from_base(f.into_base() * ratio),
        source: ElectricalImpedance::from_base(Complex64::new(50., 0.)),
        load: ElectricalImpedance::from_base(Complex64::new(45., -reactance.into_base() / ratio)),
        source_rms: ElectricPotential::from_base(10.),
    }
}

// Each frequency represents a separate design with identical nominal
// reactances at its own center frequency. A single lot coordinate correlates
// L, C and Q. Heating raises winding resistance and dielectric loss.
fn build(f: Frequency, lot: i32, delta: TemperatureDifference) -> Bank {
    let u = f64::from(lot) / 16.;
    let t = delta.into_base();
    let w = TAU * f.into_base();
    let l = 350. / w * (1. + 0.06 * u + 1e-4 * t);
    let c = (1. + 0.04 * u - 2e-4 * t) / (100. * w);
    let ql = 100. * (1. - 0.1 * u) / (1. + 0.0039 * t);
    let qc = 300. * (1. - 0.2 * u) / (1. + 0.002 * t);
    Bank::new(TRIM.map(|tap| {
        MatchingNetwork::new([
            MatchElement::SeriesInductor {
                inductance: Inductance::from_base(l * tap),
                quality: Some(Dimensionless::from_base(ql)),
                ref_freq: f,
            },
            MatchElement::SeriesCapacitor {
                capacitance: Capacitance::from_base(c),
                quality: Some(Dimensionless::from_base(qc)),
                ref_freq: f,
            },
        ])
    }))
    .unwrap()
}

// Independent scalar KVL check. Avoid ABCD, S parameters and power-wave
// gain when determining load power, winding loss and terminal stress.
fn passes(lot: i32, delta: TemperatureDifference, tap: f64, ratio: f64, limits: Limits) -> bool {
    let u = f64::from(lot) / 16.;
    let t = delta.into_base();
    let xl = 350. * tap * (1. + 0.06 * u + 1e-4 * t);
    let esr = xl * (1. + 0.0039 * t) / (100. - 10. * u);
    let b = (1. + 0.04 * u - 2e-4 * t) * 0.01;
    let g = b * (1. + 0.002 * t) / (300. - 60. * u);
    let y2 = g * g + (b * ratio).powi(2);
    let loss_r = esr + g / y2;
    let load_x = 250. / ratio;
    let x = ratio * xl - b * ratio / y2 - load_x;
    let r = 45. + loss_r;
    let denom = (50. + r).hypot(x);
    let amps = 10. / denom;
    (r - 50.).hypot(x) / denom <= limits.reflection.into_base()
        && amps <= limits.input_current.into_base()
        && amps * 45f64.hypot(load_x) <= limits.load_voltage.into_base()
        && amps * amps * loss_r <= limits.network_loss.into_base()
        && amps * amps * 45. >= limits.delivered_floor.into_base()
}

#[test]
fn correlated_tolerance_and_temperature_match_independent_series_oracle() {
    let ratios = [0.995, 1., 1.005];
    for hz in FREQUENCIES {
        let f = Frequency::from_base(hz);
        let band = ratios.map(|ratio| corner(f, ratio, ElectricalImpedance::from_base(250.)));
        for (degrees, expected) in [(-30., 29), (0., 31), (60., 30)] {
            let dt = TemperatureDifference::from_base(degrees);
            let samples = (-16..=16).map(|lot| (build(f, lot, dt), &band[..]));
            let report = Bank::manufacturing_yield(samples, limits()).unwrap();
            let mut fixed = [0; 5];
            let mut calibrated = 0;
            for lot in -16..=16 {
                let mut any = false;
                for (index, tap) in TRIM.into_iter().enumerate() {
                    if ratios
                        .into_iter()
                        .all(|ratio| passes(lot, dt, tap, ratio, limits()))
                    {
                        any = true;
                        fixed[index] += 1;
                    }
                }
                calibrated += usize::from(any);
            }
            assert_eq!(report.total, 33);
            assert_eq!(report.fixed, fixed);
            assert_eq!(report.calibrated, calibrated);
            assert_eq!(calibrated, expected);
            assert!(report.fixed.into_iter().max().unwrap() < calibrated);
        }
    }
}

#[test]
fn abrupt_detuning_dropout_and_overdrive_inhibit_until_requalified() {
    for hz in FREQUENCIES {
        let f = Frequency::from_base(hz);
        let bank = build(f, 0, TemperatureDifference::from_base(0.));
        let time = |cycles: f64| Time::from_base(cycles / hz);
        let policy = Policy {
            dwell: time(4.5),
            blanking: time(1.5),
            max_age: time(0.75),
            hysteresis: Power::from_base(0.001),
        };
        let mut ctl = Controller::new(&bank, limits(), policy).unwrap();
        let load = |x| corner(f, 1., ElectricalImpedance::from_base(x));
        // Even perfect reactance cancellation at 278 Ω would exceed 28 V RMS.
        assert!(bank.optimize(&[load(278.)], limits()).unwrap().is_none());
        let mut switches = 0;
        let mut enabled = 0;
        for (tick, x) in [
            250., 251., 252., 264., 264., 264., 264., 263., 263., 263., 222., 222., 223.,
        ]
        .into_iter()
        .enumerate()
        {
            // Include both ends of a ±1 Ω uncertainty interval.
            let mut observations = [load(x - 1.), load(x + 1.)];
            if tick == 9 {
                for c in &mut observations {
                    c.source_rms = ElectricPotential::from_base(20.);
                }
            }
            let now = time(tick as f64);
            let observed = if tick == 8 { time(7.) } else { now };
            let data = (tick != 4).then_some((observed, &observations[..]));
            let action = ctl.update(now, data).unwrap();
            match tick {
                0 | 5 | 10 => {
                    assert_eq!(action, Action::Switch([2, 3, 0][tick / 5]));
                    switches += 1;
                }
                2 | 7 | 12 => {
                    let Action::Drive(actual) = action else {
                        panic!("missed recovery at {hz} Hz, tick {tick}")
                    };
                    assert_eq!(actual.state, [2, 3, 0][tick / 5]);
                    assert!(actual.reflection <= limits().reflection);
                    assert!(actual.dissipation <= limits().network_loss);
                    assert!(actual.delivered >= limits().delivered_floor);
                    enabled += 1;
                }
                _ => assert_eq!(action, Action::Inhibit),
            }
        }
        assert_eq!((switches, enabled), (3, 3));
    }
}
