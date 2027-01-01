# Wires in one cable and the edges of a clock

A deck with ideal sources for its timing signals shows no crosstalk, no skew and no jitter. Two
parts help to replace such sources by circuits.

## A bundle of wires

`electra_ac::interconnect::WireBundle` takes the places and radii of round wires in a round
shield, and the permittivity of the insulator. It gives

- the inductance and capacitance of each pair of wires and of each wire and the shield,
- the impedance of one wire and of a pair with opposite signals, and the delay,
- a netlist of a length, with resistances, for `parse` and `parse_nonlinear`. Pairs of wires can
  change places along the cable, each with its own pitch. Pairs with one pitch turn together and
  keep their coupling to each other, so give neighbors pitches that differ by a
  factor of two.

The charge around each wire follows from 40 line charges below its surface and their images in
the shield. The impedances agree with the closed forms for a wire off the center and for two
wires within 1e-4. Wires whose charge is not resolved are refused: those of equal size with a gap
below a tenth of the radius, and thin wires closer to a thick one than a quarter of its radius.
Couplings that other wires screen to less than a billionth do not appear in the netlist.

What it assumes: one insulator in the whole shield, currents at the surface of the conductors, and
resistances that do not depend on frequency. Take ten sections or more in the length that a wave
travels during the quickest edge (`WireBundle::sections`).

## A clock against an ideal one

`Transient::measure_clock` compares all edges of a signal in one direction with an ideal clock of
the same period and the best phase. It counts missing and extra edges, and gives the range and the
root mean square of the deviations.

`tests/wire_bundle.rs` shows both: data on one wire of 1 m cable moves the edges of a clock on two
straight wires by tens of picoseconds, and by less than a quarter of that when the two are
twisted.
