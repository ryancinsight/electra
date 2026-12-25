//! Random circuits of all devices reach an operating point that passes every check, and
//! follow pulses from there.
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit};
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, Depletion, DepletionSpec, DiodeModel, JunctionDiode, Mosfet,
    MosfetSpec, PerVolt, Polarity, PowerMosfet, PowerMosfetSpec,
};
use electra_circuit::{TranSpec, parse};
use std::fmt::Write;
mod ngspice;
use ngspice::{ampere, farad, kelvin, number, ohm, second, volt};

/// SplitMix64.
struct Random(u64);
impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn part(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }
    fn node(&mut self, nodes: usize) -> String {
        match self.below(nodes + 1) {
            0 => "0".to_owned(),
            k => format!("n{k}"),
        }
    }
    /// From 10 ohm to 1 megohm.
    fn resistance(&mut self) -> f64 {
        10_f64.powf(1. + 5. * self.part())
    }
}

struct Parts {
    diodes: [DiodeModel; 3],
    bipolars: [Bipolar; 2],
    mosfets: [Mosfet; 2],
    power: [PowerMosfet; 2],
}

fn parts() -> Parts {
    let t = kelvin(27.);
    let raw = |c: f64| DepletionSpec {
        zero_bias: farad(c),
        built_in: volt(0.8),
        grading: number(0.4),
        forward: number(0.5),
    };
    let layer = |c: f64| Depletion::new(&raw(c)).unwrap();
    let diode = |series: f64| {
        let junction = JunctionDiode::new(ampere(1e-13), number(1.3), t).unwrap();
        DiodeModel::new(junction)
            .with_series(ohm(series))
            .unwrap()
            .with_depletion(layer(50e-12))
            .with_transit(second(5e-9))
            .unwrap()
    };
    let both = [Polarity::N, Polarity::P];
    let zener = JunctionDiode::new(ampere(1e-14), number(1.), t)
        .unwrap()
        .with_breakdown(volt(6.2), ampere(5e-3), number(1.3))
        .unwrap();
    let zener = DiodeModel::new(zener)
        .with_series(ohm(1.))
        .unwrap()
        .with_depletion(layer(100e-12));
    let diodes = [diode(0.), diode(0.5), zener];
    let bipolars = both.map(|polarity| {
        let spec = BipolarSpec {
            polarity,
            saturation: ampere(1e-15),
            gain: [number(180.), number(3.)],
            early: [volt(70.), volt(15.)],
            knee: [ampere(0.05); 2],
            leakage: [ampere(1e-14), ampere(1e-13)],
            base_resistance: [ohm(50.), ohm(5.)],
            emitter_resistance: ohm(0.3),
            collector_resistance: ohm(1.),
            depletion: [raw(8e-12), raw(4e-12)],
            inner_collector: number(0.7),
            transit: [second(0.4e-9), second(40e-9)],
            transit_growth: number(2.),
            transit_voltage: volt(5.),
            transit_current: ampere(0.05),
            ..Default::default()
        };
        Bipolar::new(&spec, t).unwrap()
    });
    let mosfets = both.map(|polarity| {
        let spec = MosfetSpec {
            polarity,
            threshold: volt(0.9),
            gain: ChannelGain::from_base(2e-3),
            modulation: PerVolt::from_base(0.03),
            body: volt(0.2),
            ..Default::default()
        };
        Mosfet::new(&spec, t).unwrap()
    });
    let power = both.map(|polarity| {
        let spec = PowerMosfetSpec {
            polarity,
            threshold: volt(2.5),
            gain: ChannelGain::from_base(20.),
            modulation: PerVolt::from_base(0.01),
            transition: volt(0.1),
            drain_resistance: ohm(0.01),
            source_resistance: ohm(0.003),
            gate_source: farad(1e-9),
            gate_drain: [farad(30e-12), farad(1e-9)],
            gate_drain_slope: PerVolt::from_base(0.5),
            ..Default::default()
        };
        PowerMosfet::new(&spec, diode(0.01), t).unwrap()
    });
    Parts {
        diodes,
        bipolars,
        mosfets,
        power,
    }
}

impl Parts {
    /// Two supplies of up to 20 V behind 0.1 ohm, a tree of resistors with some loops, and
    /// devices between any of the nodes. A circuit that moves has a pulse and a sine as its
    /// supplies, and capacitors and sometimes an inductor besides.
    fn circuit(
        &self,
        seed: u64,
        [nodes, devices]: [usize; 2],
        moves: bool,
    ) -> (String, NonlinearCircuit<'_>) {
        let mut random = Random(seed);
        let supplies = [40. * random.part() - 20., 20. * random.part()];
        let mut deck = String::from("RS1 s1 n1 0.1\nRS2 s2 n2 0.1\n");
        for k in 3..=nodes {
            let (to, r) = (random.node(k - 1), random.resistance());
            writeln!(deck, "RT{k} n{k} {to} {r}").unwrap();
        }
        for k in 0..nodes / 2 {
            let (a, b, r) = (random.node(nodes), random.node(nodes), random.resistance());
            if a != b {
                writeln!(deck, "RX{k} {a} {b} {r}").unwrap();
            }
        }
        let mut used = Vec::new();
        for k in 0..devices {
            let (kind, sign) = (random.below(5), random.below(2));
            let ends: [String; 4] = std::array::from_fn(|_| random.node(nodes));
            let diode = if kind == 0 { random.below(3) } else { 0 };
            used.push((format!("X{k}"), kind, sign, ends, diode));
        }
        if moves {
            let other = 40. * random.part() - 20.;
            let edge = [0., 1e-9, 20e-9][random.below(3)];
            let pulse = format!("PULSE({} {other} 100n {edge} 20n 300n 700n)", supplies[0]);
            writeln!(deck, "V1 s1 0 {pulse}\nV2 s2 0 SIN({} 3 2MEG)", supplies[1]).unwrap();
            for k in 0..nodes / 2 {
                let (a, b) = (random.node(nodes), random.node(nodes));
                let c = 1e-12 * 10_f64.powf(4. * random.part());
                if a != b {
                    writeln!(deck, "CX{k} {a} {b} {c}").unwrap();
                }
            }
            if random.below(2) == 0 {
                let l = 1e-8 * 10_f64.powf(4. * random.part());
                writeln!(deck, "LX n3 lx {l}\nRL lx 0 {}", random.resistance()).unwrap();
            }
        } else {
            writeln!(deck, "V1 s1 0 {}\nV2 s2 0 {}", supplies[0], supplies[1]).unwrap();
        }
        let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
        for (name, kind, sign, [a, b, c, d], diode) in &used {
            match kind {
                0 => net.diode(name, [a, b], &self.diodes[*diode]),
                1 | 2 => net.bipolar(name, [a, b, c], &self.bipolars[*sign]),
                3 => net.mosfet(name, [a, b, c, d], &self.mosfets[*sign]),
                _ => net.power_mosfet(name, [a, b, c], &self.power[*sign]),
            }
            .unwrap();
        }
        (deck, net)
    }
}

const NEWTON: usize = 10_000;

#[test]
fn every_random_circuit_has_an_operating_point() {
    let parts = parts();
    let options = NewtonOptions {
        max_iterations: NEWTON,
        ..Default::default()
    };
    for (count, size) in [(300, [6, 3]), (150, [12, 10]), (20, [30, 40])] {
        for seed in 0..count {
            let (deck, net) = parts.circuit(seed, size, false);
            if let Err(error) = net.operating_point(options) {
                panic!("{size:?}, seed {seed}: {error}\n{deck}");
            }
        }
    }
}

#[test]
fn every_random_circuit_follows_its_sources() {
    let parts = parts();
    let options = NewtonOptions {
        max_iterations: NEWTON,
        ..Default::default()
    };
    let spec = TranSpec {
        step: electra_circuit::Time::from_base(50e-9),
        stop: electra_circuit::Time::from_base(1e-6),
        start: electra_circuit::Time::from_base(0.),
        max_step: None,
    };
    for (count, size) in [(15, [6, 3]), (5, [12, 10])] {
        for seed in 0..count {
            let (deck, net) = parts.circuit(seed, size, true);
            match net.transient_with(spec, options) {
                Ok(run) => assert_eq!(run.samples.len(), 21),
                Err(error) => panic!("{size:?}, seed {seed}: {error}\n{deck}"),
            }
        }
    }
}
