//! Matched ngspice-47 PSP103_VA 103.6.0 circuits. Replay with
//! `python3 -B scripts/psp103/circuits.py --osdi PATH` from the repository root.
//! Each row compares both signed measurements independently. No fitted scale,
//! offset, time shift, magnitude normalization or analysis-specific floor.
use super::{
    MetricSeries, SourceValue, Tolerance, TransientAccuracy, assert_passed, compare_series,
    interpolate_at, parse_dat_rows, parse_nonlinear,
};

struct Circuit {
    name: &'static str,
    deck: &'static str,
    dc: &'static str,
    ac: &'static str,
    tran: &'static str,
}

const INVERTER: Circuit = Circuit {
    name: "inverter",
    deck: include_str!("psp103/inverter.cir"),
    dc: include_str!("psp103/inverter-dc.dat"),
    ac: include_str!("psp103/inverter-ac.dat"),
    tran: include_str!("psp103/inverter-tran.dat"),
};

const AMPLIFIER: Circuit = Circuit {
    name: "amplifier",
    deck: include_str!("psp103/amplifier.cir"),
    dc: include_str!("psp103/amplifier-dc.dat"),
    ac: include_str!("psp103/amplifier-ac.dat"),
    tran: include_str!("psp103/amplifier-tran.dat"),
};

const LOCAL_INVERTER: Circuit = Circuit {
    name: "local-inverter",
    deck: include_str!("psp103/local-inverter.cir"),
    dc: include_str!("psp103/local-inverter-dc.dat"),
    ac: include_str!("psp103/local-inverter-ac.dat"),
    tran: include_str!("psp103/local-inverter-tran.dat"),
};

const LOCAL_AMPLIFIER: Circuit = Circuit {
    name: "local-amplifier",
    deck: include_str!("psp103/local-amplifier.cir"),
    dc: include_str!("psp103/local-amplifier-dc.dat"),
    ac: include_str!("psp103/local-amplifier-ac.dat"),
    tran: include_str!("psp103/local-amplifier-tran.dat"),
};

type Row = [f64; 3];
const OUTPUT: [&str; 2] = ["V(out)", "I(VDD)"];

fn reference(data: &str) -> Vec<Row> {
    let rows: Vec<Row> = parse_dat_rows(data)
        .into_iter()
        .map(|row| row.try_into().expect("scale and two measurements"))
        .collect();
    assert!(rows.windows(2).all(|p| p[0][0] < p[1][0]));
    rows
}

fn compare(name: &str, labels: [&str; 2], expected: &[Row], actual: &[Row]) {
    assert_eq!(actual.len(), expected.len(), "{name} sample count");
    let scale: Vec<_> = expected.iter().map(|r| r[0]).collect();
    for (row, &x) in actual.iter().zip(&scale) {
        // Cumulative SPICE increments differ from direct index multiplication
        // by at most a few hundred roundings on the 161-point grid.
        assert!(
            (x - row[0]).abs() <= 256. * f64::EPSILON * x.abs(),
            "{name} grid mismatch {x} vs {}",
            row[0]
        );
    }
    for (i, label) in labels.iter().enumerate() {
        let want: Vec<_> = expected.iter().map(|r| r[i + 1]).collect();
        let got: Vec<_> = actual.iter().map(|r| r[i + 1]).collect();
        assert_passed(
            name,
            compare_series(&[MetricSeries {
                name: label,
                scale: &scale,
                got: &got,
                want: &want,
                tol: Tolerance::default(),
            }]),
        );
    }
}

impl Circuit {
    fn transfer(&self) {
        let deck = parse_nonlinear(self.deck).unwrap();
        let net = deck.build().unwrap();
        let expected = reference(self.dc);
        let mut sweep = net.dc_sweep(deck.options()).unwrap();
        let mut rows = Vec::new();
        while let Some(sample) = sweep.next_point().unwrap() {
            let SourceValue::Voltage(input) = sample.excitation else {
                panic!("VIN sweep")
            };
            let voltage = sample.result.voltage("out").unwrap();
            let current = sample
                .result
                .linear
                .probes
                .amperes
                .iter()
                .find(|(n, _)| n.eq_ignore_ascii_case("VDD"))
                .unwrap()
                .1;
            rows.push([input.into_base(), voltage.into_base(), current.into_base()]);
        }
        compare(self.name, OUTPUT, &expected, &rows);
    }

    fn gain(&self) {
        let deck = parse_nonlinear(self.deck).unwrap();
        let expected = reference(self.ac);
        let ac = deck.ac_sweep(deck.options()).unwrap();
        let rows: Vec<_> = ac
            .iter()
            .map(|pt| {
                let v = pt
                    .volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case("out"))
                    .unwrap()
                    .1
                    .into_base();
                [pt.frequency.into_base(), v.re, v.im]
            })
            .collect();
        assert!(rows[0][1] < -1.0, "inverting voltage gain");
        compare(self.name, ["Vr(out)", "Vi(out)"], &expected, &rows);
    }

    fn transient(&self) {
        let deck = parse_nonlinear(self.deck).unwrap();
        let net = deck.build().unwrap();
        let expected = reference(self.tran);
        let times: Vec<_> = expected.iter().map(|r| r[0]).collect();
        // All decks run through 320 ns on a 2 ns reporting grid. Reject
        // a truncated table even when every surviving row is correct.
        assert_eq!(times.len(), 161);
        let spec = deck.tran_spec().unwrap();
        let tran = net
            .transient_within(spec, deck.options(), TransientAccuracy::default())
            .unwrap();
        let mut t = Vec::new();
        let mut v = Vec::new();
        let mut i = Vec::new();
        for s in &tran.samples {
            t.push(s.time.into_base());
            v.push(
                s.volts
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case("out"))
                    .unwrap()
                    .1
                    .into_base(),
            );
            i.push(
                s.amperes
                    .iter()
                    .find(|(n, _)| n.eq_ignore_ascii_case("VDD"))
                    .unwrap()
                    .1
                    .into_base(),
            );
        }
        assert!(t.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(
            t[0] <= times[0] && t[t.len() - 1] >= times[times.len() - 1],
            "incomplete TR-BDF2 waveform"
        );
        let volts = interpolate_at(&t, &v, &times);
        let currents = interpolate_at(&t, &i, &times);
        let rows: Vec<_> = (0..=160)
            .zip(volts)
            .zip(currents)
            .map(|((j, v), i)| [f64::from(j) * 2e-9, v, i])
            .collect();
        compare(self.name, OUTPUT, &expected, &rows);
    }
}

#[test]
fn inverter_dc_transfer() {
    INVERTER.transfer();
}
#[test]
fn inverter_ac_gain() {
    INVERTER.gain();
}
#[test]
fn inverter_tr_bdf2() {
    INVERTER.transient();
}
#[test]
fn amplifier_dc_transfer() {
    AMPLIFIER.transfer();
}
#[test]
fn amplifier_ac_gain() {
    AMPLIFIER.gain();
}
#[test]
fn amplifier_tr_bdf2() {
    AMPLIFIER.transient();
}

#[test]
fn local_inverter_dc_transfer() {
    LOCAL_INVERTER.transfer();
}
#[test]
fn local_inverter_ac_gain() {
    LOCAL_INVERTER.gain();
}
#[test]
fn local_inverter_tr_bdf2() {
    LOCAL_INVERTER.transient();
}
#[test]
fn local_amplifier_dc_transfer() {
    LOCAL_AMPLIFIER.transfer();
}
#[test]
fn local_amplifier_ac_gain() {
    LOCAL_AMPLIFIER.gain();
}
#[test]
fn local_amplifier_tr_bdf2() {
    LOCAL_AMPLIFIER.transient();
}
