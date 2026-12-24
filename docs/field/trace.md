# Track impedance from direct current to the skin limit

`electra_board_field::trace` solves the cross section of a track with its return copper. At a few megahertz a wide track no longer carries a uniform current, although its copper is thinner than the skin depth. A 0.5 mm track of 35 µm copper, 0.2 mm above a 10 mm wide plane, has these values:

| Frequency | Resistance (Ω/m) | Loop inductance (nH/m) |
| ---: | ---: | ---: |
| DC | 1.034 | 537 |
| 100 kHz | 1.104 | 434 |
| 2 MHz | 1.376 | 282 |
| 10 MHz | 1.861 | 270 |
| 100 MHz | 5.34 | 256 |

## Series impedance

`SeriesLoop::new` divides every conductor into filaments of uniform current, finer near the surfaces. The filaments obey `ρJ + jωA = E`, with the logarithmic vector potential of all the current. Skin effect, proximity effect and the spreading of the return current in a finite plane follow from this one equation. Any number of return bars is allowed, for example two planes or an equally wide track below.

The filament equations are diagonalized once into decaying current patterns. Each pattern is a resistor in series with an inductor, so the model is passive at every frequency. A further frequency costs one sum over the patterns.

| Highest frequency | Set-up | Each frequency |
| ---: | ---: | ---: |
| 1 MHz | 0.7 ms | 0.1 µs |
| 10 MHz | 4 ms | 0.3 µs |
| 100 MHz | 31 ms | 0.8 µs |
| 1 GHz | 184 ms | 1.3 µs |

These are release times for the track above on a two-core x86-64 Linux machine. `at` returns `None` above the highest frequency given to `new`, because the mesh does not resolve it.

## Capacitance and characteristic impedance

`ShuntSection::microstrip` and `ShuntSection::stripline` solve for the charge on the surface of the thick track. Exact image charges represent the substrate and the planes, which are taken as infinitely wide. The same solution without the dielectric gives the external inductance. `ShuntSection::line` joins both parts and a loss tangent into an `electra_ac::interconnect::Line`.

## Accuracy

`scripts/verify-trace-reference.py` computes the references with unrelated methods and compares them with the committed [fixture](../../crates/electra-board-field/tests/fixtures/trace.csv).

| Result | Reference | Largest difference |
| --- | --- | ---: |
| Resistance, three cross sections, 1 kHz to 100 MHz | Finite volumes, extrapolated from two meshes | 0.26 % |
| Loop inductance, same cases | Same | 0.17 % |
| Capacitance of four thick striplines | Exact Schwarz–Christoffel map | 0.0013 % |
| Capacitance of five microstrips | Finite volumes, extrapolated from two meshes | 0.03 % |

Other mesh pairs move the finite-volume references by less than 0.1 %. The resistance difference is largest near the highest frequency, where the outer cells are 0.3 skin depths wide. Give `new` a higher limit if that matters.

```sh
cargo test --locked -p electra-board-field --test trace
python3 scripts/verify-trace-reference.py --meshes 1 2
```

## Limits

- The bars are centred on one vertical axis and separated vertically. Coplanar returns and coupled pairs need a cross section without this symmetry.
- The route is uniform. Bends, vias and pads are not included.
- The fields are quasi-static. The model has no dispersion and no radiation.
- Copper is smooth. Foil roughness raises the loss when the skin depth is close to the roughness.
- The dielectric loss is of first order in the loss tangent.
