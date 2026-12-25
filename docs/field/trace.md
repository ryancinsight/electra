# Track impedance from direct current to the skin limit

`electra_board_field::trace` solves the cross section of a track with its return copper. At a few megahertz a wide track no longer carries a uniform current, although its copper is thinner than the skin depth. A 0.5 mm track of 35 µm copper, 0.2 mm above a 10 mm wide plane, has these values:

| Frequency | Resistance (Ω/m) | Loop inductance (nH/m) |
| ---: | ---: | ---: |
| DC | 1.034 | 537 |
| 100 kHz | 1.104 | 434 |
| 2 MHz | 1.375 | 282 |
| 10 MHz | 1.862 | 270 |
| 100 MHz | 5.352 | 256 |

## Series impedance

`SeriesLoop::new` takes the conductor as an `electra_ac::conductor::Metal`, for example `Metal::annealed_copper` at the temperature of the board. It divides every conductor into filaments of uniform current, finer near the surfaces. The filaments obey `ρJ + jωA = E`, with the logarithmic vector potential of all the current. Skin effect, proximity effect and the spreading of the return current in a finite plane follow from this one equation. Any number of return bars is allowed, for example two planes or an equally wide track below.

The filament equations are diagonalized once into decaying current patterns, each a resistor in series with an inductor. A further frequency costs one sum over the patterns.

A filament of uniform current misses the change of the current inside itself. This makes the resistance too low by an amount of second order in the filament size. The same integrals also give the solution on filaments joined in fours, which are twice as large, and the difference between the two solutions removes most of the error.

| Highest frequency | Filaments in one half | Set-up | Each frequency |
| ---: | ---: | ---: | ---: |
| 1 MHz | 104 | 5 ms | 0.4 µs |
| 10 MHz | 152 | 5 ms | 0.4 µs |
| 100 MHz | 352 | 35 ms | 0.9 µs |

These are processor times of a release build for the track above on a two-core x86-64 Linux machine. Give `new` the highest frequency that you need. `at` returns `None` above it, because the mesh does not resolve the skin depth there.

## Capacitance and characteristic impedance

`ShuntSection::microstrip` and `ShuntSection::stripline` solve for the charge on the surface of the thick track. Exact image charges represent the substrate and the planes, which are taken as infinitely wide. The same solution without the dielectric gives the external inductance. A section takes about 5 ms at any permittivity. `ShuntSection::line` joins both parts and a loss tangent into an `electra_ac::interconnect::Line`.

## Accuracy

`scripts/verify-trace-reference.py` computes the references with unrelated methods and compares them with the committed [fixture](../../crates/electra-board-field/tests/fixtures/trace.csv).

| Result | Reference | Largest difference |
| --- | --- | ---: |
| Resistance, six cross sections, 1 kHz to 100 MHz | Finite volumes, extrapolated from two meshes | 0.12 % |
| Loop inductance, same cases | Same | 0.11 % |
| Capacitance of four thick striplines | Exact Schwarz–Christoffel map | 0.0013 % |
| Capacitance of seven microstrips, relative permittivity 1 to 1,000 | Finite volumes, extrapolated from two meshes | 0.033 % |

Each loop is solved with its own frequency as the highest one, where the filaments are as coarse as they get. The six cross sections include tracks 3 mm wide and 105 µm thick, and 10 mm wide and 35 µm thick. Other mesh pairs move the finite-volume references by less than 0.1 %, so most of the listed difference can come from the references. A separate check of 34 other sections found at most 0.21 % in resistance and 0.11 % in inductance. Expect 0.2 % in general.

```sh
cargo test --locked -p electra-board-field --test trace
python3 scripts/verify-trace-reference.py --meshes 1 2
```

## Limits

- The bars are centred on one vertical axis and separated vertically. Coplanar returns and coupled pairs need a cross section without this symmetry.
- The route is uniform. Bends, vias and pads are not included.
- The fields are quasi-static. The model has no dispersion and no radiation.
- All bars have the same metal, with the permeability of vacuum.
- Copper is smooth. Foil roughness raises the loss when the skin depth is close to the roughness.
- The dielectric loss is of first order in the loss tangent.
