//! Gate circuits against matrices, the Fourier transform and the laws of relaxation.
use aequitas::systems::si::quantities::{Angle, Time};
use electra_graph::Digraph;
use electra_quantum::{Gate, GateCircuit, GateTimes, Mixed, Pauli, Pure, QuantumError, Relaxation};
use eunomia::Complex64;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const fn rad(x: f64) -> Angle {
    Angle::from_base(x)
}
const fn s(x: f64) -> Time {
    Time::from_base(x)
}

/// Generator of Marsaglia (xorshift).
struct Coin(u64);
impl Coin {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 33) as usize) % n
    }
}

fn gates(angle: f64) -> Vec<Gate> {
    let a = rad(angle);
    let (sin, cos) = angle.sin_cos();
    let c = |re, im| Complex64::new(re, im);
    vec![
        Gate::X,
        Gate::Y,
        Gate::Z,
        Gate::H,
        Gate::S,
        Gate::Sdg,
        Gate::T,
        Gate::Tdg,
        Gate::Sx,
        Gate::Rx(a),
        Gate::Ry(a),
        Gate::Rz(a),
        Gate::Phase(a),
        Gate::Unitary([[c(cos, 0.), c(0., sin)], [c(0., sin), c(cos, 0.)]]),
        Gate::Cx,
        Gate::Cz,
        Gate::ControlledPhase(a),
        Gate::Swap,
        Gate::ISwap,
        Gate::Rzz(a),
        Gate::Ccx,
    ]
}

fn random(coin: &mut Coin, qubits: usize, count: usize) -> GateCircuit {
    let mut circuit = GateCircuit::new(qubits).unwrap();
    while circuit.operations().len() < count {
        let all = gates(coin.below(1000) as f64 * 0.01 - 5.);
        let gate = all[coin.below(all.len())];
        if gate.qubits() > qubits {
            continue;
        }
        let mut places: Vec<usize> = (0..qubits).collect();
        for k in 0..gate.qubits() {
            places.swap(k, k + coin.below(qubits - k));
        }
        circuit.add(gate, &places[..gate.qubits()]).unwrap();
    }
    circuit
}

fn near(a: &[Complex64], b: &[Complex64]) -> bool {
    a.iter().zip(b).all(|(a, b)| (*a - *b).norm_sqr() < 1e-22)
}

/// State after a circuit by whole matrices: each entry by the bits of its row and column.
fn by_matrices(circuit: &GateCircuit) -> Vec<Complex64> {
    let states = 1_usize << circuit.qubits();
    let mut state = vec![Complex64::new(0., 0.); states];
    state[0] = Complex64::new(1., 0.);
    for operation in circuit.operations() {
        let matrix = operation.gate.matrix();
        let n = 1 << operation.qubits.len();
        let inner = |index: usize| -> usize {
            let bits = operation.qubits.iter().enumerate();
            bits.map(|(k, q)| (index >> q & 1) << k).sum()
        };
        let mask: usize = operation.qubits.iter().map(|q| 1 << q).sum();
        state = (0..states)
            .map(|row| {
                let columns = (0..states).filter(|column| column & !mask == row & !mask);
                columns.fold(Complex64::new(0., 0.), |sum, column| {
                    sum + matrix[inner(row) * n + inner(column)] * state[column]
                })
            })
            .collect();
    }
    state
}

#[test]
fn states_are_those_of_the_whole_matrices() {
    let mut coin = Coin(0x9E37_79B9_7F4A_7C15);
    for case in 0..200 {
        let circuit = random(&mut coin, 1 + case % 5, 25);
        let state = Pure::zero(circuit.qubits())
            .unwrap()
            .after(&circuit)
            .unwrap();
        assert!(
            near(state.amplitudes(), &by_matrices(&circuit)),
            "{circuit:?}"
        );
        // Without noise the density matrix is the product of the state with itself.
        let mixed = Mixed::zero(circuit.qubits())
            .unwrap()
            .after(&circuit)
            .unwrap();
        assert!((mixed.fidelity(&state).unwrap() - 1.).abs() < 1e-12);
        let axes: Vec<(usize, Pauli)> = (0..circuit.qubits())
            .filter(|_| coin.0 & 1 == 0 || case % 2 == 0)
            .zip([Pauli::X, Pauli::Y, Pauli::Z, Pauli::Y, Pauli::X])
            .collect();
        let means = [state.mean(&axes).unwrap(), mixed.mean(&axes).unwrap()];
        assert!((means[0] - means[1]).abs() < 1e-12);
        for k in 0..1 << circuit.qubits() {
            assert!((state.probability(k) - mixed.probability(k)).abs() < 1e-12);
        }
    }
}

#[test]
fn gates_have_their_usual_relations() {
    let state = |list: &[(Gate, &[usize])]| {
        let mut circuit = GateCircuit::new(3).unwrap();
        // A start at which every relation shows, also in the phase.
        for q in 0..3 {
            circuit.add(Gate::Ry(rad(0.7 + q as f64)), &[q]).unwrap();
            circuit.add(Gate::Rz(rad(0.3 - q as f64)), &[q]).unwrap();
        }
        for (gate, qubits) in list {
            circuit.add(*gate, qubits).unwrap();
        }
        Pure::zero(3).unwrap().after(&circuit).unwrap()
    };
    let same = |a: &[(Gate, &[usize])], b: &[(Gate, &[usize])]| {
        assert!(
            near(state(a).amplitudes(), state(b).amplitudes()),
            "{a:?} {b:?}"
        );
    };
    same(&[(Gate::Sx, &[1]), (Gate::Sx, &[1])], &[(Gate::X, &[1])]);
    same(&[(Gate::T, &[0]), (Gate::T, &[0])], &[(Gate::S, &[0])]);
    same(
        &[
            (Gate::S, &[0]),
            (Gate::Sdg, &[0]),
            (Gate::T, &[0]),
            (Gate::Tdg, &[0]),
        ],
        &[],
    );
    same(
        &[(Gate::H, &[2]), (Gate::X, &[2]), (Gate::H, &[2])],
        &[(Gate::Z, &[2])],
    );
    same(
        &[(Gate::H, &[2]), (Gate::Cz, &[0, 2]), (Gate::H, &[2])],
        &[(Gate::Cx, &[0, 2])],
    );
    same(
        &[
            (Gate::Cx, &[0, 1]),
            (Gate::Cx, &[1, 0]),
            (Gate::Cx, &[0, 1]),
        ],
        &[(Gate::Swap, &[0, 1])],
    );
    same(
        &[
            (Gate::Cz, &[0, 1]),
            (Gate::Swap, &[0, 1]),
            (Gate::S, &[0]),
            (Gate::S, &[1]),
        ],
        &[(Gate::ISwap, &[0, 1])],
    );
    same(
        &[
            (Gate::Cx, &[2, 0]),
            (Gate::Rz(rad(1.1)), &[0]),
            (Gate::Cx, &[2, 0]),
        ],
        &[(Gate::Rzz(rad(1.1)), &[0, 2])],
    );
    same(
        &[(Gate::ControlledPhase(rad(PI)), &[1, 2])],
        &[(Gate::Cz, &[1, 2])],
    );
    // The usual circuit for the gate on three qubits.
    let ccx: [(Gate, &[usize]); 15] = [
        (Gate::H, &[2]),
        (Gate::Cx, &[1, 2]),
        (Gate::Tdg, &[2]),
        (Gate::Cx, &[0, 2]),
        (Gate::T, &[2]),
        (Gate::Cx, &[1, 2]),
        (Gate::Tdg, &[2]),
        (Gate::Cx, &[0, 2]),
        (Gate::T, &[1]),
        (Gate::T, &[2]),
        (Gate::H, &[2]),
        (Gate::Cx, &[0, 1]),
        (Gate::T, &[0]),
        (Gate::Tdg, &[1]),
        (Gate::Cx, &[0, 1]),
    ];
    same(&ccx, &[(Gate::Ccx, &[0, 1, 2])]);
}

#[test]
fn the_quantum_fourier_transform_is_the_discrete_one() {
    let n = 5;
    for start in [0, 1, 11, 31] {
        let mut circuit = GateCircuit::new(n).unwrap();
        for q in (0..n).filter(|q| start >> q & 1 == 1) {
            circuit.add(Gate::X, &[q]).unwrap();
        }
        for q in (0..n).rev() {
            circuit.add(Gate::H, &[q]).unwrap();
            for lower in (0..q).rev() {
                let angle = PI / f64::from(1 << (q - lower));
                circuit
                    .add(Gate::ControlledPhase(rad(angle)), &[lower, q])
                    .unwrap();
            }
        }
        for q in 0..n / 2 {
            circuit.add(Gate::Swap, &[q, n - 1 - q]).unwrap();
        }
        let state = Pure::zero(n).unwrap().after(&circuit).unwrap();
        let states = 1 << n;
        let expected: Vec<Complex64> = (0..states)
            .map(|k| {
                let (sin, cos) = (TAU * (start * k % states) as f64 / states as f64).sin_cos();
                Complex64::new(cos, sin) * (states as f64).sqrt().recip()
            })
            .collect();
        assert!(near(state.amplitudes(), &expected));
    }
}

#[test]
fn every_order_that_keeps_the_dependencies_gives_the_same_state() {
    let mut coin = Coin(0x2545_F491_4F6C_DD1D);
    for _ in 0..60 {
        let circuit = random(&mut coin, 4, 30);
        let count = circuit.operations().len();
        let mut graph = Digraph::new(count);
        for (before, after) in circuit.dependencies() {
            graph.link(before, after);
        }
        assert!(graph.order().is_ok());
        let mut done = vec![false; count];
        let mut other = GateCircuit::new(4).unwrap();
        for _ in 0..count {
            let ready: Vec<usize> = (0..count)
                .filter(|k| !done[*k])
                .filter(|k| (0..count).all(|b| done[b] || !graph.successors(b).contains(k)))
                .collect();
            let next = ready[coin.below(ready.len())];
            done[next] = true;
            let operation = &circuit.operations()[next];
            other.add(operation.gate, &operation.qubits).unwrap();
        }
        let states = [&circuit, &other].map(|c| Pure::zero(4).unwrap().after(c).unwrap());
        assert!(near(states[0].amplitudes(), states[1].amplitudes()));
        assert_eq!(circuit.depth(), other.depth());
        // Gates of a layer share no qubit.
        for layer in circuit.layers() {
            let mut used = [false; 4];
            for q in layer.iter().flat_map(|k| &circuit.operations()[*k].qubits) {
                assert!(!std::mem::replace(&mut used[*q], true));
            }
        }
    }
}

const TIMES: GateTimes = GateTimes {
    one: s(20e-9),
    two: s(200e-9),
    three: s(600e-9),
};

#[test]
fn a_schedule_starts_gates_when_their_qubits_are_free() {
    let mut circuit = GateCircuit::new(3).unwrap();
    circuit
        .add(Gate::H, &[0])
        .unwrap()
        .add(Gate::Cx, &[0, 1])
        .unwrap();
    circuit
        .add(Gate::X, &[2])
        .unwrap()
        .add(Gate::Cz, &[1, 2])
        .unwrap();
    let schedule = circuit.schedule(&TIMES).unwrap();
    let spans: Vec<[f64; 2]> = schedule
        .spans
        .iter()
        .map(|span| span.map(|t| (t.into_base() * 1e9).round()))
        .collect();
    assert_eq!(spans, [[0., 20.], [20., 220.], [0., 20.], [220., 420.]]);
    assert!((schedule.total.into_base() - 420e-9).abs() < 1e-20);
    let wrong = GateTimes {
        one: s(-1.),
        ..TIMES
    };
    assert_eq!(circuit.schedule(&wrong).unwrap_err(), QuantumError::Time);
}

#[test]
fn lifetimes_act_as_exponentials() {
    let life = Relaxation {
        energy: s(50e-6),
        phase: s(30e-6),
    };
    let wait = 40;
    let run = |first: Gate| {
        let mut circuit = GateCircuit::new(2).unwrap();
        circuit.add(first, &[0]).unwrap();
        // Gates on the other qubit make the first one wait.
        for _ in 0..wait {
            circuit.add(Gate::X, &[1]).unwrap();
        }
        let start = Mixed::zero(2).unwrap();
        start.relaxing(&circuit, &TIMES, &[life; 2]).unwrap()
    };
    // The gate is at the end of its 20 ns, at which the first qubit was still at zero.
    let time = f64::from(wait - 1) * 20e-9;
    let one = run(Gate::X);
    let [z, x] = [(-time / 50e-6).exp(), (-time / 30e-6).exp()];
    assert!((one.mean(&[(0, Pauli::Z)]).unwrap() - (1. - 2. * z)).abs() < 1e-14);
    assert!((one.probability(0b01) + one.probability(0b11) - z).abs() < 1e-14);
    let turned = run(Gate::Ry(rad(FRAC_PI_2)));
    assert!((turned.mean(&[(0, Pauli::X)]).unwrap() - x).abs() < 1e-14);
    let sum: f64 = (0..4).map(|k| turned.probability(k)).sum();
    assert!((sum - 1.).abs() < 1e-14);
}

#[test]
fn noise_keeps_a_state_possible() {
    let mut coin = Coin(5);
    for _ in 0..40 {
        let circuit = random(&mut coin, 3, 20);
        let energy = 1e-6 * (1 + coin.below(50)) as f64;
        let life = Relaxation {
            energy: s(energy),
            phase: s(energy * 0.1 * (1 + coin.below(20)) as f64),
        };
        let noisy = Mixed::zero(3)
            .unwrap()
            .relaxing(&circuit, &TIMES, &[life; 3])
            .unwrap();
        let sum: f64 = (0..8).map(|k| noisy.probability(k)).sum();
        assert!((sum - 1.).abs() < 1e-12);
        // Every state that can be asked for has a probability from zero to one.
        for _ in 0..10 {
            let ask = random(&mut coin, 3, 12);
            let pure = Pure::zero(3).unwrap().after(&ask).unwrap();
            let fidelity = noisy.fidelity(&pure).unwrap();
            assert!((-1e-12..=1. + 1e-12).contains(&fidelity), "{fidelity}");
        }
    }
}

#[test]
fn what_does_not_fit_is_refused() {
    assert_eq!(GateCircuit::new(0).unwrap_err(), QuantumError::Size(0));
    assert_eq!(Pure::zero(31).unwrap_err(), QuantumError::Size(31));
    assert_eq!(Mixed::zero(14).unwrap_err(), QuantumError::Size(14));
    let mut circuit = GateCircuit::new(2).unwrap();
    for qubits in [&[0, 0][..], &[0], &[0, 2]] {
        let error = circuit.add(Gate::Cx, qubits).unwrap_err();
        assert_eq!(error, QuantumError::Qubits(qubits.to_vec()));
    }
    let one = Complex64::new(1., 0.);
    for gate in [Gate::Rx(rad(f64::NAN)), Gate::Unitary([[one; 2]; 2])] {
        assert_eq!(circuit.add(gate, &[0]).unwrap_err(), QuantumError::Gate);
    }
    let mismatch = QuantumError::Mismatch {
        circuit: 2,
        state: 3,
    };
    assert_eq!(
        Pure::zero(3).unwrap().after(&circuit).unwrap_err(),
        mismatch
    );
    let long = Relaxation {
        energy: s(1e-6),
        phase: s(3e-6),
    };
    let state = Mixed::zero(2).unwrap();
    let error = state.relaxing(&circuit, &TIMES, &[long; 2]).unwrap_err();
    assert_eq!(error, QuantumError::Relaxation);
    let state = Pure::zero(2).unwrap();
    assert_eq!(
        state.mean(&[(2, Pauli::Z)]).unwrap_err(),
        QuantumError::Qubits(vec![2])
    );
}
