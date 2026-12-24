# Windings, core loss and wound components

`electra_ac::magnetics::winding` computes the resistance and leakage reactance of a winding over frequency. `magnetics::Steinmetz` computes the loss of a core for sinusoidal and arbitrary flux. `magnetics::Inductor` and `magnetics::Transformer` combine a winding, a core and lumped capacitances into a part with terminals.

## Windings

The layers lie in the window of a high-permeability core. The field runs parallel to the layers and rises from zero to `N I / b` across the winding.

| Model | Solution |
| --- | --- |
| `FoilWinding` | Exact for foils over the full breadth: `R [x coth x + 2 m (m − 1) x tanh(x/2)]` for layer `m`, `x = (1 + j) t/δ` |
| `WireWinding` | Exact for round wires in regular or staggered layers. Multipoles around every wire, Bessel functions inside it, and sums over the endless rows that the mirror images in the core form |
| `LitzWinding` | Strands of a regular array in the local field `H / (1 − f m)`, with fill factor `f` and relative dipole `m` of a strand |
| `SeriesWinding` | Measured resistance and leakage inductance |

The row sums of `WireWinding` do not depend on frequency and are prepared once, in a time that does not depend on the pitch. Eight multipoles per wire are the default. The API documentation lists their error by pitch, depth and permeability: at a pitch of 1.1 diameters it is 1e-7 up to four skin depths and 3e-4 up to thirty. A frequency costs one small factorization, shared by all layers, and a few sweeps over the layers.

The usual closed forms leave out the distortion of the field between round turns. Over 1 to 10 layers, pitches of 1.05 to 2 diameters and up to 16 skin depths they are off by −14 % to 60 % (foil) and 0 to 122 % (undistorted field). The table gives the resistance over its DC value from `WireWinding`, then the error of Dowell's equivalent foil with a porosity factor and of a wire in an undistorted field, in percent. Turn and layer pitch are equal.

| Pitch / wire diameter | Layers | d/δ = 1 | d/δ = 2 | d/δ = 4 | d/δ = 16 |
| ---: | ---: | --- | --- | --- | --- |
| 1.1 | 1 | 1.034 (0, 0) | 1.445 (1, 2) | 3.178 (1, 35) | 12.64 (1, 55) |
| 1.1 | 3 | 1.369 (1, 0) | 5.793 (3, 10) | 21.47 (1, 70) | 85.13 (−5, 114) |
| 1.1 | 10 | 5.175 (4, 1) | 55.31 (4, 12) | 231.0 (0, 74) | 933.7 (−9, 118) |
| 1.25 | 3 | 1.286 (1, 0) | 4.822 (5, 7) | 18.79 (8, 52) | 73.85 (2, 93) |
| 2 | 1 | 1.011 (0, 0) | 1.156 (0, 0) | 2.043 (13, 7) | 7.848 (20, 13) |
| 2 | 10 | 2.272 (3, 0) | 18.87 (11, 3) | 102.5 (51, 19) | 451.6 (40, 37) |

## Core loss

`Steinmetz::sinusoidal` is `k f^α B^β` through one measured point. `Steinmetz::fit` takes three points of a loss chart. `Steinmetz::periodic` applies the improved generalized Steinmetz equation to a flux with straight lines between its corners. It splits the waveform into the major loop and all minor loops in one pass. `Steinmetz::resistance` turns the loss at a flux amplitude into the parallel resistance that `Inductor` and `Transformer` take.

## Components

An `Inductor` is `(winding + (jωL ∥ R_core)) ∥ C`. A `Transformer` has a series winding on each side of an ideal ratio, the magnetizing inductance and the core resistance on the primary side, and capacitances across both windings and between them. Both are generic over the winding type. The input current is the sum of the branch currents, so a high magnetizing impedance does not cancel.

## Limits

- Turns are straight over the skin depth, and the field has no end effects along the breadth. The core has no gap near the winding. The fringing field of a gap adds loss.
- Strands of a litz wire are fully transposed. Loss between bundles is outside the model.
- The capacitances are lumped values from a measurement or a field solver. A part is valid up to its first winding resonance.
- The core is linear. Its loss resistance holds at one flux amplitude. Saturation, bias and temperature are outside the model, and so is the relaxation loss after fast edges.

## Verification

- `WireWinding` agrees within 2e−5 with quadratic finite elements for four windings of one to four layers, regular and staggered. The finite elements converge to the solution as their mesh is refined. A separate Python program with the same multipoles agrees within 2e−13 on 60 random windings.
- `FoilWinding` agrees within 1e−13 with the layer-by-layer solution in 40-digit arithmetic, `LitzWinding` within 0.3 % with twelve layers of strands solved one by one.
- `Transformer` and `Inductor` agree with ngspice 42 within 1e−12 and 1e−11 from 1 kHz to 60 MHz, across their resonances. Without loss the transformer gives the same values as `CoupledInductors`.
- The core loss reproduces the Steinmetz law for a sampled sine, the closed form for triangles, and a separate recursive splitting for irregular waveforms with nested loops.

One frequency of a winding takes about 6,000 instructions for one layer, 28,000 for three and 160,000 for ten (Rust 1.97, x86-64, counted with Valgrind).

```sh
cargo test --locked -p electra-ac --test winding --test winding_components --test core_loss
```
