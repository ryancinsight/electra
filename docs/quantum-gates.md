# Quantum gate circuits

`electra-quantum` solves circuits of quantum gates. The hardware below them is in other crates: Josephson junctions, SQUIDs and cryogenic noise in `electra-circuit`, resonators and the modes of a qubit with their lifetimes in `electra-ac`.

`GateCircuit` holds 21 kinds of gates on one to three qubits, among them any unitary gate on one qubit. Qubit `k` is bit `k` of the index of a state. `GateCircuit::dependencies` gives which gate needs which, as the edges of a directed graph without loops for `electra_graph::Digraph`, `layers` and `depth` what can act at the same time, and `schedule` the start and end of each gate for given durations.

| State | Most qubits | Memory then | Noise |
| --- | ---: | ---: | --- |
| `Pure` | 30 | 16 GiB | none |
| `Mixed` | 13 | 1 GiB | relaxation (`T1`) and dephasing (`T2`) of each qubit |

`Mixed::relaxing` lets every qubit relax for the whole schedule, also while it waits. Each gate acts at the end of its duration. Relaxation leads to the state zero, which holds for a temperature far below the energy of the qubit.

Limits: errors of the gates themselves, heating, leakage to higher levels, crosstalk between qubits, measurement within a circuit, pulses and OpenQASM are not modeled.

Evidence: random circuits of one to five qubits give the states of a product of whole matrices, for all kinds of gates. Known relations between the gates hold including the phase. The quantum Fourier transform gives the discrete one. Every order that keeps the dependencies gives the same state. Populations and phases fall as `exp(-t/T1)` and `exp(-t/T2)` to 14 digits, and states with noise keep all probabilities between zero and one.
