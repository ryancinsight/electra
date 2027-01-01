# Checks beyond the nominal run

A simulation with the wanted gate times shows that a switched circuit works with these times. Two solvers that agree show that the equations are solved. Neither says that a driver can keep the times, that a value taken for granted is the one of a real part, or what a failure does. These questions have checks of their own. A check that nobody ran is reported as well.

| Question | Check | Needs |
| --- | --- | --- |
| Which switches must never close together? | `SwitchedNetlist::shorts` | Connections |
| Can the driver close them by its errors? | `Timeline::tight` | Gate times, mismatch from the data sheet |
| Does every pulse pass the driver? | `Timeline::brief` | Gate times, shortest pulse |
| Where does a coil current go when switches open? | `SwitchedNetlist::stranded` | Connections, largest current |
| Is every switch and diode within its rating? | `Watch`, `SwitchedNetlist::unrated` | Ratings |
| Does the voltage at a closing hang on the phase of a ring? | `SwitchedCircuit::closings` | Gate times, start state, tolerance of parts and driver |
| What does a single fault do? | `Campaign` | Gate times, start state |
| Do the faults stay within the ratings at both ends of the supply range? | `electra_review::review_supply_range` | A campaign at each end |
| Does the result hang on a value that somebody assumed? | `electra_review::review_inputs` | Range of each value |
| Which drivers, wires and supplies does a deck take as ideal? | `electra_review::review_ideals` | The deck |

The first seven are in `electra_circuit::transient::circuit::qualify`. `electra_review::review_switching` turns them into [findings](design-review.md) with the facts behind each, as text, JSON or SARIF.

## Ideal inputs

A run has no late edge, no crosstalk and no supply noise if the circuit holds nothing that makes them, and it does not say so. `review_ideals` names the sources that switch devices with no impedance in between, the signals that nothing couples to another one, and the supplies without a path of their own. `WireBundle` gives the [wires of one cable](wire-bundles.md) with their couplings.

## Shorts

`shorts` lists the smallest sets of switches that join two nodes held by voltage sources. A diode counts in its own direction, so the set tells which transistor of a pair that blocks both ways has to be off. Inductors up to 10 nH and resistors up to 10 Ω count as wires, since the inductance of a layout delays a short circuit and does not prevent it. `Wiring` changes both limits. A closed switch counts whatever its resistance is. A supply that nothing ties to the reference has its own levels, and a path that leads through another supply counts its voltage. Give a level that a large capacitor holds as a source.

The sets of a T-type leg, a three-input matrix converter and an active neutral-point-clamped leg are the known commutation rules of these converters. In the last one the two inner transistors form no set of their own: they join two levels only together with an outer one.

## Gate times

A `Timeline` holds the windows of a pattern, once or periodic. `steps` gives them to `SwitchedCircuit::periodic`. The gap of a set is the least difference between the delays of two outputs that closes the whole set at some instant. For a pair with a dead time it is that dead time. Every edge can come early or late by half of the mismatch. Take the mismatch as the sum of output matching, rising against falling edge, part to part, jitter and the time that the transistor needs to turn off. `rounded` puts the edges on the grid of a digital timer first. A switch whose window is as long as the period is always on and has no edge.

## Coils

`stranded` follows the current out of each end of a coil through closed switches and diodes. An end that reaches neither the reference nor the other end is reported with the nodes that it still reaches and the capacitance that the current charges, and `rise` gives the voltage `I √(L/C)`. That is an estimate for the choice of the cases to simulate. The review asks for every gate state of the pattern and for the state with all switches open.

## Ratings

A `Device` is one physical part with its limits. `Watch` follows the exact solution of a run and halves its step until the curve between two instants agrees with it to 1e-4 of the largest value. It reports the largest voltage and current, the time above the current limit, and the heat. `Rating::spike` allows a short time above the current limit for the discharge of the own output capacitance at a hard turn-on. `Rating::share` applies a derating. A switch or diode without a rating is named by `unrated`.

## Closings

The charge of the node behind an open switch rings with every coil at that node. The switch then closes against little or much voltage, depending on the phase, and the loss follows. A nominal run has one phase. If somebody optimized the gate times or the parts, it is the best one, and no comparison between two solvers shows that.

`closings` gives the voltage at each closing, and its least and largest value within the time by which the instant can move. `Drift` sets that time: the error of the driver, plus a share of the time since the last edge of a switch at the same node. Nodes that switches and diodes join count as one, those behind a coil or a supply do not. Two legs that meet at a node held by a capacitor alone count as one as well. A ring drifts with its age, by half of the tolerance of its inductance or capacitance. A dead time of a few nanoseconds therefore has a short span, and a ring that began microseconds ago a long one. What comes after an edge is a run in which only this switch stays open.

The review reports a closing whose voltage changes by more than a fifth of the largest one within its span. It leaves out closings that stay below a tenth of the voltage limit. A coil that has no path if the switch closes late is an error.

## Faults

`Campaign::single_faults` lists each edge moved by the given times, each pulse lost, and each switch stuck or shorted since the start of each pulse. `Campaign::stops` adds a stop at even instants. `Fault::Delays` holds the fixed errors of one board. The protection consists of an interlock between sets of switches, permits that let a gate turn on only at the right voltage, checks at given instants with the delay from the comparator to the gates, and a plan of gate states after a trip. Compare the report with and without it. A check has to end within the run; one that cannot be decided is an error.

A stuck gate is seen by the interlock. A shorted transistor is not, as in hardware. A run in which a coil current loses its path ends with `CircuitError::InterruptedCurrent`, which is a result of its own.

A load, a cable and a driver fail as well. `Fault::Bridged` joins two nodes, such as those of a shorted load. `Fault::Broken` opens the connection that a resistor stands for, such as the lead of a load. The nodes behind it need a path to the reference of their own. `Fault::Dropped` pulls the gates of one driver low, whatever the pattern and the stop plan ask, as a driver does that loses its supply. Give each at even instants over a period. The review names each kind that no run contains.

Give every part that conducts a `Device`, clamps and the output stage included, and report all of them. A list of some parts hides the others.

## Supply range

Stresses under a fault do not scale with the supply. The drops of diodes stay the same, output capacitances fall with the voltage, and channels saturate. `review_supply_range` asks for runs with faults at both ends of a stated range, and reports each part beyond its rating and each run that ends early at any point within it. In a pair of transistors in series, give the two parts different capacitances and gate delays, since equal ones share the voltage by construction.

## Clamps

`Stress` gives the largest current, the time above the limit, the heat and the charge of each part. Compare the largest current in normal operation with the repetitive rating and that of a single fault with the surge rating of the data sheet for its length. The model has no recovery of a junction diode. For a `Device` of that diode alone, `Stress::charge` times the reverse voltage bounds what it costs. If that is not small, use a diode without stored charge, or a model with recovery from the [device library](semiconductor-models.md).

## Assumed values

`review_inputs` runs a simulation again with each assumed input at both ends of its range and reports those that move a result by more than a limit. An assumed input without a range is an open finding. Inputs with a source are not varied.

## Limits

- Switches change at once. Add half of the rise time to the edges, and the turn-off time to the mismatch.
- `shorts` and `stranded` read connections. A switch in its current limit counts as closed.
- A campaign has single faults. Run two at once by giving the second one as part of the pattern or the netlist.
- `Fault::Shorted` puts the resistance of the channel in parallel without a current limit. A part that fails open is `Fault::Stuck` with `on: false`, with its reverse conduction still there.
- Capacitors, coils and resistors have no automatic coverage check. Give them a `Device` where their rating matters.

## Verification

`crates/electra-circuit/tests/switching_qualify.rs` compares the sets of three known converter legs, the gaps of patterns that reach across the period, the voltage rise of an interrupted coil against the solved circuit, and the heat of each kind of fault against its pulse length. On a half bridge an overlap of 2 ns ends at the saturation current, an interlock prevents it, and a check ends a shorted transistor after its delay. The largest current and the time above a limit do not depend on the step of the watch. The voltage at a closing on a ringing node and its range agree with the formula of the ring, at any place of the edge within the period. The low side of a synchronous leg at light load has no finding, and its high side, which closes on the ring, has one. The currents and charges with a shorted and an open load agree with Ohm's law. `crates/electra-review/tests/switching_review.rs` covers the findings.
