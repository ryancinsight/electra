# Nonlinear DC, small-signal AC and transient analysis

`nonlinear::NonlinearCircuit` connects diodes and transistors to the nodes of a parsed deck and solves the DC bias, transfer curves, operating-point small-signal AC frequency sweeps, and companion transient waveforms. The [device models](semiconductor-models.md) come from `electra_circuit::semiconductor`. Decks do not parse `.model`, `D`, `Q` or `M` cards yet, so semiconductor instances are added in Rust while linear `R`, `C`, `L`, `V`, `I`, controlled sources and transient waveforms (`SIN`, `PULSE`, `PWL`) come from `parse`.

```rust
let mut stage = NonlinearCircuit::new(parse(deck)?);
stage.bipolar("Q1", ["out", "base", "lead"], &model)?;
let point = stage.operating_point(Default::default())?;
let collector = point.device("Q1").unwrap()[0];
```

## Method

The unknowns and the normalized equations are those of the [linear solvers](modified-nodal-analysis.md). Each device adds the currents and slopes of its model at the last voltages, and Newton's method solves for the change. The residual is computed in twice the working precision. An iteration ends when no device was limited, the change is below about 1e-12 of each unknown or down to rounding, and every node and source passes the checks of the linear solvers with the exact device currents.

A step across the knee of a junction goes with the logarithm of the voltage, a gate voltage stops near the threshold that it crosses, and a drain voltage grows at most fourfold. If 60 iterations are not enough, each node is held at its last voltage by a conductance that falls from step to step. These are the implicit time steps of a circuit with a capacitor at every node. A trigger therefore changes its state at its threshold as the real circuit does, and a sweep up and a sweep down show its hysteresis. If that fails as well, all sources rise together from zero.

The first iteration orders and factors the matrix. Later ones keep the pivot order and the pattern of the fill and only compute new values, until a pivot falls below 0.001 of its row. A sweep needs no memory after its preparation.

Emitter and collector resistances of a transistor are resistors with inner nodes such as `Q1#emitter`. The resistances of diodes and power MOSFETs are solved inside the model and need no nodes.

## Comparison with ngspice 42

The decks are in [`examples/nonlinear`](../examples/nonlinear). The [tests](../crates/electra-circuit/tests/nonlinear_dc.rs) read the linear cards from the same files.

| Circuit | Points | Largest difference |
| --- | ---: | --- |
| NPN and PNP amplifier, supply 0 to 15 V, all Gummel–Poon effects | 11 | 5e-10 V, 4e-13 A |
| Differential pair with active load and current mirror | 25 | 1.1e-9 V, 5e-14 A |
| CMOS inverter with body effect | 26 | 2.4e-10 V, 4e-16 A |
| Diode bridge with series resistances, ±24 V | 17 | 6e-11 V, 3e-12 A |
| Regulator with a breakdown diode, −4 V to 20 V | 25 | 3e-10 V, 4e-12 A |
| Half bridge of power MOSFETs, −400 A to 60 A | 24 | 2e-11 V, 2e-12 A |
| Logarithmic amplifier with a gain of 200,000 | 20 | 4e-11 V |

ngspice 42 uses the 2014 values of k and q. The tests scale the temperature by the ratio of k/q, 3.4e-7, to compare the models alone. The decks of the amplifier, the pair and the regulator set GMIN to 1 fS, because ngspice also puts it across the substrate junction, which these models do not have.

A further test connects 1 to 40 devices at random to the nodes of random resistor networks with two supplies. All of its 470 circuits, and all of 6,000 in a longer run, reached an operating point.

## Speed

A square grid of 0.1 Ω resistors with a diode of 0.2 Ω from every node to the reference, with 31 points from 0 to 1.5 V. `nonlinear_profile` in the crate's examples prints both sides.

| Nodes | Factor again in each iteration | Same pivots |
| ---: | ---: | ---: |
| 100 | 28 ms | 7 ms |
| 1,600 | 1,130 ms | 220 ms |
| 10,000 | 11,100 ms | 3,570 ms |

ngspice 42 took 36 s for the grid of 10,000 nodes on the same two-core machine, as long as Electra for 1,600 nodes and about a quarter of its time for 100. Its default tolerances are 1e-3, against 1e-10 here.

## Small-signal AC and companion transient analysis

- **Small-signal AC (`NonlinearCircuit::small_signal`)**: linearizes conductances and differential charges (`DiodeModel` depletion and transit capacitance including the series-resistance pole, `Bipolar` `C_be`, `C_trans`, `C_bc` inner/outer, and `PowerMosfet` `C_gs`, `C_gd`, `C_ds`) together with linear `R`, `C`, `L` and controlled sources at the converged DC operating point. Complex MNA frequency sweeps verify physical KCL and branch-voltage residuals (`crates/electra-circuit/tests/small_signal_ac.rs`).
- **Companion transient (`NonlinearCircuit::transient` and `transient_with`)**: integrates linear `C`/`L` and semiconductor depletion/transit charges via charge-conserving Backward Euler (at discontinuous waveform jumps) and Trapezoidal steps with Newton-Raphson damping/continuation, reusing `direct::sparse::Replay` and checking KCL and branch-voltage residuals (`crates/electra-circuit/tests/nonlinear_transient.rs`).

## Limits

- Several solutions give the one that the iteration reaches first, which can be an unstable one. There is no way yet to prescribe a start.
- An ideal junction directly across a source of several volts has no finite current. Give it its series resistance.
- `leakage` puts 1 pS beside each junction, as GMIN does in SPICE. Zero gives the bare models.
- Charges take no part in a DC operating-point or sweep analysis (`operating_point`, `dc_sweep`); use `small_signal` or `transient` when reactive or stored-charge effects are required.
