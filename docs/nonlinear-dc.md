# Nonlinear DC, small-signal AC and transient analysis

`nonlinear::NonlinearCircuit` connects diodes, transistors, and behavioral `B` sources to the nodes of a parsed deck and solves the DC bias, transfer curves, small-signal response over frequency, pole-zero stability (`SmallSignal::pole_zero`), adjoint small-signal thermal/shot/flicker (`1/f`) noise (`SmallSignal::noise_sweep` / `noise_sweep_with`), transients (with optional `.ic` via `transient_with_ic`), Shooting-Newton periodic steady-state with Floquet stability (`shooting_pss`), and single- or two-tone harmonic balance (`harmonic_balance` / `two_tone_harmonic_balance` for PSS, THD, `IM3`, `IIP3`, and `OIP3`). The [device models](semiconductor-models.md) come from `electra_circuit::semiconductor`. Decks can be loaded directly with `parse_nonlinear` / `parse_nonlinear_file` (supporting `.include`, nested `.subckt`/`.ends`/`X`, `.model` for `D`/`NPN`/`PNP`/`NMOS`/`PMOS` including `KF`/`AF` flicker noise, `D`/`Q`/`M` instances, `B` behavioral `I=`/`V=` sources with forward-mode AD, `.param`/`{expr}`, `.temp`, `.ac`, `.dc`, `.tran`, `.ic`, `.noise`, `.pz`, `.options`, `AC` source phasors, `EXP`/`SFFM`/`AM`/`SIN`/`PULSE`/`PWL` waveforms, and `.control`/`.endc`), with `NonlinearDeck::{pole_zero, run_pole_zero, noise_sweep, run_noise, shooting_pss, two_tone_harmonic_balance, initial_conditions}` wrappers, or constructed in Rust by adding devices to a linear deck from `parse`. `electra_circuit::raw::RawFile` exports and reads SPICE3/ngspice ASCII and binary `.raw` files (CLI `--raw OUT.raw` on `dc`/`ac`/`tran`), and `electra_circuit::analysis::stats` provides `dc_sensitivity`, `corner_analysis`, and deterministic seeded `monte_carlo`. The CLI supports `electra ac FILE` (CSV `freq_Hz,node,real_V,imag_V,mag_V,phase_deg`), `electra pz FILE`, and `electra noise FILE`; `op`, `dc`, and `tran` auto-route nonlinear decks through `parse_nonlinear_file` when `file_looks_nonlinear` matches.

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

The decks are in [`examples/nonlinear`](../examples/nonlinear). Both [`nonlinear_dc.rs`](../crates/electra-circuit/tests/nonlinear_dc.rs) (programmatic models) and [`spice_nonlinear_decks.rs`](../crates/electra-circuit/tests/spice_nonlinear_decks.rs) (unmodified `.cir` decks parsed via `parse_nonlinear`, including `.param`, `{expr}`, `.temp`, `.ac`, `EXP`, and CLI paths) validate against the ngspice 42 reference `.dat` files.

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

ngspice 42 took 36 s for the grid of 10,000 nodes on the same two-core machine, somewhat longer than Electra for 1,600 nodes and about 40 % of its time for 100. Its default tolerances are 1e-3, against 1e-10 here.

## Charges

`small_signal`, `transient`, `transient_with` and `transient_within` also use the charges of the models: depletion layers and transit times of diodes and bipolar transistors, and the gate and body diode charges of power MOSFETs. They solve a network with a node behind each series resistance of a diode or power MOSFET, because the charges lie there. The operating point comes from the network without these nodes. `Mosfet` has no charges; connect its capacitances as parts.

- **Frequency response.** The slopes of all currents and charges at the operating point give `(G + jωC) x = b`. It is solved as a real system of twice the size with the sparse factor of the DC analysis, and refined until every node and source passes its check. `sweep` keeps one order of elimination.
- **Transients.** Charges and fluxes follow TR-BDF2, a trapezoidal stage and a second backward one with one common matrix. The method is of second order and damps stiff parts, so nothing rings after a diode turns off. Each stage is a DC problem with the charges as conductances and current sources, and passes the same checks. What a step takes off a charge at one terminal arrives at the other, at any step size.
- **Steps.** The error of a step follows from the third derivative of every charge, and the circuit itself turns it into errors of the voltages and of the currents of inductors and voltage sources. `TransientAccuracy` limits them, by default to 1e-4 of the largest value so far, 1 µV and 1 nA. Steps end at each output and at each corner of a source. After a corner three short implicit steps find the new currents. They have an error limit too and get shorter for a ring that starts there, so they hardly damp it up to about 3,000 periods between two outputs. An output exactly on a jump shows the circuit after these three steps, up to 3e-4 of a print step later. The rounding of a charge does not count as an error. They also carry a circuit without charges over a jump of its state, such as that of a latch.

The decks are in [`examples/nonlinear`](../examples/nonlinear) and the tests in [`nonlinear_dynamic.rs`](../crates/electra-circuit/tests/nonlinear_dynamic.rs). The references of ngspice 42 have steps of 2 ns, 25 ps, 1 ps and 5 ps. With half of that they still move by 9e-8, 5e-5, 2e-7 and 5e-4 V.

| Circuit | Largest difference at the default accuracy | With 1e-7 |
| --- | --- | --- |
| Rectifier, 10 V at 10 kHz, diode with 200 ns transit time | 4e-4 V | 6e-6 V |
| Common-emitter stage, 100 mV pulse of 10 ns edges | 2.3e-3 V | 6e-5 V |
| CMOS inverter with 1 pF, 2 ns edges | 2.0e-3 V | 2.3e-5 V |
| Power MOSFET that switches 48 V with an inductive load and diode recovery | 0.63 V on edges of 48 V in 60 ns, 0.10 A | 0.019 V, 3e-3 A |
| Common-emitter stage, 10 Hz to 10 GHz | 1e-10, relative | |
| Power MOSFET behind large resistances, 1 kHz to 10 GHz | 1e-12, relative | |

ngspice leaves the slopes of a base resistance with `RBM` out of its AC matrix, although its DC result has them. The deck has a constant resistance for that reason; with `RBM=8 IRB=40u` the difference is 0.2 %, and this response is the derivative of the DC result.

A pulse on a line of 100 inductors and 100 reverse-biased diodes, whose edge steepens on the way (`transient_profile`), 200 outputs of 1 ns on the same two-core machine:

| | Largest error at three nodes | Best time |
| --- | ---: | ---: |
| `relative` 1e-3 | 0.14 V | 73 ms |
| Default, 1e-4 | 0.041 V | 105 ms |
| `relative` 1e-5 | 0.013 V | 157 ms |
| ngspice 42, default | 2.1 V | 17 ms |
| ngspice 42, `reltol=1e-5 trtol=1` | 0.083 V | 63 ms |

The error is the difference from a run with 1e-8. Both programs take about the same time for the same error. The steps need no memory after the first one; only the outputs do.

## Limits

- Several solutions give the one that the iteration reaches first, which can be an unstable one. There is no way yet to prescribe a start.
- An ideal junction directly across a source of several volts has no finite current. Give it its series resistance.
- `leakage` puts 1 pS beside each junction, as GMIN does in SPICE. Zero gives the bare models.
- The accuracy applies to each step, so errors add up. A ring loses 0.6 to 0.9 times `relative` of its largest amplitude in each period. At the default this is 0.6 % after 100 periods, 22 % after 3,000 and all of it after some 15,000. Its frequency is 7e-4 too low at the default, an error that falls with the power 2/3 of `relative`. For linear circuits that ring for long, use the [switched solver](switched-linear.md). It propagates the exact solution between switching events and damps nothing. Its diodes have a constant forward voltage and no recovery.
- The finest accuracy is 1e-10, 1 pV and 1 fA. Finer ones are refused, because the rounding would then decide the steps.
- `parse_nonlinear` reads `AC mag [phase_deg]` phasors on `V`/`I` cards for `.ac` sweeps (`AcSpec` / `AcSweepKind`); programmatic `small_signal` calls pass explicit `AcExcitation` values.
- `parse_nonlinear` uses, skips as harmless, or refuses each statement of a deck by name. A model parameter that only stores charge leaves DC analyses available and refuses the others.
- The command line keeps the linear reader and its `--solver` choice for a deck without devices, `.temp`, `.options`, `.ac`, `.noise`, `.pz`, `.ic`, `uic` and arithmetic.
- Transient initial conditions are supported via `.ic V(node)=val` / `I(inductor)=val` and `NonlinearCircuit::transient_with_ic`. With `uic` on `.tran`, or `InitialConditions::without_operating_point`, there is no operating point: capacitors, inductors, devices and lines start from `IC=`, `.ic` or zero, and the first output has the values just after that start. Programmatic DC operating-point initial guesses are not yet exposed.

## Noise of parts from data sheets

An amplifier that stands in a circuit as a controlled source has no noise of its own there. `SmallSignal::noise_sweep_with` adds what the data sheet states: `NoiseGenerator::Voltage` in series with a voltage source, which may be one of 0 V at the input, and `NoiseGenerator::Current` between two nodes. Both take amplitude densities of `aequitas` in V/√Hz and A/√Hz. The generators are white and independent. Their contributions carry the suffix `:added`.
