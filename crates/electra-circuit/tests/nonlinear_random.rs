//! Random circuits of all devices reach an operating point that passes every check.
use electra_circuit::nonlinear::{NewtonOptions, NonlinearCircuit};
use electra_circuit::parse;
use electra_circuit::semiconductor::{
    Bipolar, BipolarSpec, ChannelGain, DiodeModel, JunctionDiode, Mosfet, MosfetSpec, PerVolt,
    Polarity, PowerMosfet, PowerMosfetSpec,
};
use std::fmt::Write;
mod ngspice;
use ngspice::{ampere, kelvin, number, ohm, volt};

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

/// Two supplies of up to 20 V behind 0.1 ohm, a tree of resistors with some loops, and
/// devices between any of the nodes.
#[test]
fn every_random_circuit_has_an_operating_point() {
    let t = kelvin(27.);
    let diode = |series: f64| {
        let junction = JunctionDiode::new(ampere(1e-13), number(1.3), t).unwrap();
        DiodeModel::new(junction).with_series(ohm(series)).unwrap()
    };
    let both = [Polarity::N, Polarity::P];
    let zener = JunctionDiode::new(ampere(1e-14), number(1.), t)
        .unwrap()
        .with_breakdown(volt(6.2), ampere(5e-3), number(1.3))
        .unwrap();
    let zener = DiodeModel::new(zener).with_series(ohm(1.)).unwrap();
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
            ..Default::default()
        };
        PowerMosfet::new(&spec, diode(0.01), t).unwrap()
    });
    let options = NewtonOptions {
        max_iterations: 10_000,
        ..Default::default()
    };
    for (count, nodes, devices) in [(300, 6, 3), (150, 12, 10), (20, 30, 40)] {
        for seed in 0..count {
            let mut random = Random(seed);
            let supplies = [40. * random.part() - 20., 20. * random.part()];
            let mut deck = format!(
                "V1 s1 0 {}\nV2 s2 0 {}\nRS1 s1 n1 0.1\nRS2 s2 n2 0.1\n",
                supplies[0], supplies[1]
            );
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
            let mut net = NonlinearCircuit::new(parse(&deck).unwrap());
            for k in 0..devices {
                let (kind, sign) = (random.below(5), random.below(2));
                let [a, b, c, d] = std::array::from_fn(|_| random.node(nodes));
                let name = format!("X{k}");
                match kind {
                    0 => net.diode(&name, [&a, &b], &diodes[random.below(3)]),
                    1 | 2 => net.bipolar(&name, [&a, &b, &c], &bipolars[sign]),
                    3 => net.mosfet(&name, [&a, &b, &c, &d], &mosfets[sign]),
                    _ => net.power_mosfet(&name, [&a, &b, &c], &power[sign]),
                }
                .unwrap();
            }
            if let Err(error) = net.operating_point(options) {
                panic!("{nodes} nodes, seed {seed}: {error}\n{deck}");
            }
        }
    }
}
