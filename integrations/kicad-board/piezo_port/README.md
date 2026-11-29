# Passive piezoelectric load board

This small-signal electrical coupon connects a one-volt RMS source at J1 to a
piezoelectric load at PZ1 through a 47 Ω source resistor. J1 and PZ1 are
two-pin header land patterns. The second pin on each is the return. The load
model is a synthetic, single-mode Butterworth–Van Dyke circuit. The 8 Ω,
250 µH and 100 pF motional branch is in parallel with 1 nF. These are the
declared values of this fixture. Its reference is an electrical calculation.
Acoustic output and measured transducer parameters are outside this comparison.

For angular frequency ω, the motional impedance is
`Zm = 8 + j(ωL − 1/(ωCm))` and the port voltage is
`Vp = 1 / (1 + 47(1/Zm + jωC0))`. Its motional current is `Vp/Zm`.
RMS phasors give resistor power as `|I|²R`. The reference evaluates these
expressions at five frequencies, including the series resonance and the
lossless antiresonance landmark. The independent Leto nodal solve reads the
original deck. The replay compares its node-derived currents and real powers
to the series/parallel reference. It uses the 0.1% relative AC-response budget
for each nonzero complex phasor and each real power. [AC criteria](../../../docs/checklist.md#v03)

KiCad reopens the two-layer board, compares all six terminals with the
source, resistor and shunt-capacitance rows in the deck, checks the resistor
value, and runs DRC. The manufacturing reader checks Gerber and Excellon
coordinates, nets, placements, parts and outline. Four plated holes and
the two-sided header pads give ten copper-layer pad records.

The desktop workflow installs the solver and fabrication reader in a fresh
prefix on each host. Its `piezo-port-<OS>` artifact contains this model
description, the board and deck, raw node voltages and KCL residuals, reference
and observed phasors and powers, DRC JSON and the manufacturing package.
