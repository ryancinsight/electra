# Semiconductor models

`electra_circuit::semiconductor` evaluates diodes and transistors at one temperature. Each model takes typed parameters with the meaning of the SPICE model cards and returns its currents with their derivatives, and its charges with their capacitances.

| Model | Contains | Leaves out |
| --- | --- | --- |
| `JunctionDiode` | Ideal junction, the change of its saturation current with temperature, reverse breakdown | Series resistance, charge |
| `DiodeModel` | Junction with series resistance, depletion charge and transit time | High injection, conductivity modulation |
| `Recovery` | Reverse recovery of a p-i-n diode with a lifetime and a diffusion time, after Lauritzen and Ma (1991) | Forward recovery, depletion charge |
| `Npn` | Ideal transport model | Everything below |
| `Bipolar` | Gummel–Poon NPN and PNP: Early effect, high injection, leakage, base resistance with crowding, both depletion charges, transit time over bias, temperature | Quasi-saturation, breakdown, substrate junction, excess phase, self-heating |
| `LongChannelNmos` | Square law for a positive drain voltage | Everything below |
| `Mosfet` | SPICE level 1 with four terminals: body effect, channel-length modulation, bulk junctions, both signs of Vds, temperature, optional weak inversion | Velocity saturation, short channels, charges |
| `PowerMosfet` | VDMOS law of ngspice: triode factor, mobility loss, weak inversion, drift and source resistance, body diode with its breakdown, nonlinear gate to drain charge, temperature, plateau and gate charge curve | Quasi-saturation of the drift region, gate resistance, self-heating |

A drift resistance always grows with T^1.5 unless `drain_exponent` says otherwise. ngspice lists the same default for `TEXP0`, but keeps `RD` constant if the card does not set it.

A P-channel or PNP part takes the parameters of its mirror image, with `Polarity::P`. The threshold of a P-channel enhancement type is therefore positive here.

## Comparison with ngspice 42

Each deck in [`examples/semiconductor`](../examples/semiconductor) writes the reference beside it. ngspice 42 uses the 2014 values of k and q. The tests scale the temperature by the ratio of k/q, 3.4e-7, so that they compare the models and not the constants. The data of each part hold at a temperature other than 27 °C, to which SPICE refers its capacitances.

| Deck | Range | Largest relative difference |
| --- | --- | --- |
| `diode-charge.cir` | −60 V to 3 V, −40 to 125 °C | 2e-7 current, 6e-8 conductance and capacitance |
| `recovery.cir` | 10 A at 200 A/µs, transient analysis of the charge equations | 4e-4 A of 9.8 A |
| `gummel-poon.cir` | 72 bias points, −40 to 110 °C, NPN and PNP | 5e-8 for currents, conductances, capacitances and base resistance |
| `level1-mosfet.cir` | 48 bias points, both signs of Vds, −40 and 110 °C, N and P | 3e-7 |
| `power-mosfet.cir` | 40 bias points from −0.7 V to 40 V, 27 and 130 °C, N and P | 7e-7 currents and slopes, 2e-8 capacitances |
| `reverse-channel.cir` | Parts whose current the series resistances raise, −3 V to 15 V | 2e-9 |
| `gate-charge.cir` | 0 to 80 nC at 48 V and 20 A, transient analysis | 2e-11 C |

Currents below a floor stated in each test are compared with that floor. Two differences are deliberate:

- ngspice replaces the exponential of a reverse junction by a cubic, or by its limit in level 1, which changes currents of the order of the saturation current. These models keep the exponential.
- Two slopes that ngspice reports are not the derivatives of its own currents: `gmbs` of level 1 with a forward bulk junction, and `gm` and `gds` of VDMOS at a negative drain voltage. Here every slope is the derivative of the current, and tests check it by differences.

## Charges

Charges are integrals of the capacitances in closed form, so a circuit that stores them conserves charge. They are charges at given voltages. With a transit time, a diode stores the charge of its forward current only. ngspice also multiplies the breakdown current by `TT`, but the carriers of a breakdown leave the depletion layer with the field and are not stored behind it, so a diode in breakdown with both differs from ngspice. `Depletion::at`, `DiodeModel::charge`, `PowerMosfet::gate_drain_charge` and `PowerMosfet::drain_source_charge` are rising functions of one voltage, as a voltage-dependent capacitor needs them. The operating point and transfer curves use the currents only. `NonlinearCircuit::small_signal` and `transient` in the [nonlinear analysis](nonlinear-dc.md) use the charges of `DiodeModel`, `Bipolar` and `PowerMosfet` too.
