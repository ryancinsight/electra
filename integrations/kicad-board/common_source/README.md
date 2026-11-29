# Common-source amplifier coupon

Q1 exposes gate, drain and source on three labeled coupon lands. Its body is
tied to its source. A 2 kΩ drain resistor connects it to the 5 V supply.
Three single-pad contacts expose gate bias, supply and return. The lands
describe a test fixture. No vendor transistor or package is qualified.

The archived ngspice 44.2 deck specifies a level-1 ideal MOSFET at 27 °C,
with 1 V threshold, 100 µA/V² process transconductance, a 10:1 aspect ratio,
and zero body effect and channel-length modulation. At 2 V gate bias the
saturation law gives 0.5 mA, a 4 V drain and 1 mS transconductance. The
incremental voltage gain is −2 V/V. The deck contains no capacitances, so
this gain is real and independent of frequency over its three sample points.

The installed `common_source` example computes the operating point and
incremental gain through Electra’s typed channel model. Its output uses
current entering the named terminal, positive power delivered by the
supply and positive power dissipated in each load. The replay compares all
six DC quantities with the load-line solution and the gain with the original
ngspice trace, using the published 1% transistor response budget.
[Transistor qualification](../../../docs/checklist.md#v05)

The native desktop workflow archives the board, model deck, reference and
simulated traces, DRC report, two copper layers, drill files, BOM and
placement list. The independent manufacturing reader checks eight front-pad
records, five component designators and placements, and zero drill hits.
