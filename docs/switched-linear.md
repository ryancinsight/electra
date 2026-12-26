# Switched linear networks

`electra_circuit::transient::LinearMode` propagates a linear network exactly between switching events. Use it when a circuit changes configuration at known instants, such as a converter phase, a clamp interval or a released node.

Each mode is `dx/dt = A x + b`, with the state `x` in SI base units (capacitor voltages in V, inductor currents in A). `over` returns the affine map of the state across a duration. `then` composes maps in time order. `periodic_state` returns the start state that a pattern reproduces, for a full period or for half a period of a half-wave symmetric drive. `square_integral` integrates the square of a linear output, which gives the energy a resistance dissipates.

## Circuits from parts

`transient::circuit::SwitchedNetlist` builds the modes from parts, so no state matrix is written by hand. It takes resistors, capacitors, inductors with mutual coupling, voltage and current sources, switches, current-limited switches, diodes and piezoelectric elements, all with Aequitas quantities. A capacitor may depend on its voltage and an inductor on its current. `prepare` checks the connections and picks the states: the voltages of the capacitors that close no loop of capacitors and voltage sources, in construction order, then every inductor current.

- `run` follows a gate pattern. A diode that starts or stops and a switch that enters or leaves its current limit are found by the solver at their exact instants. `until` ends a step when a voltage or current crosses a level.
- `periodic` solves for the periodic state by Newton's method. The sensitivity includes the shift of every event, so a slow output filter does not slow the search.
- `Phase::voltage` and `Phase::current` return typed outputs, and `energy` integrates the energy that a part takes up. The energies of all parts and the change of `stored_energy` add up to zero.

The current of an inductor that loses its path when a switch opens returns `CircuitError::InterruptedCurrent`. Add the capacitance of the switch, a diode or a snubber.

A diode is a forward voltage and a series resistance without reverse recovery. A limited switch is a resistance up to its limit and a constant current beyond.

A series of gate patterns of one circuit runs faster on one `Run`: `Run::periodic` keeps the conduction patterns that the earlier ones prepared.

### Capacitance over voltage, inductance over current

The output capacitance of a transistor falls with its voltage and a core saturates with its current. `CapacitanceCurve` and `InductanceCurve` hold the charge over the voltage and the flux over the current as a chain of straight lines. `nonlinear_capacitor` and `nonlinear_inductor` place them.

- `output` takes the curve of a switched-off `PowerMosfet` from its body diode and its gate to drain charge.
- `junction` is the depletion law of SPICE (CJO, VJ, M, FC), `saturating` a soft core, `tabulated` takes points of a data sheet, `fitted` any rising function of charge or flux, and `steps` sets each piece.
- `mirrored` makes the curve even, for a transistor pair that blocks both ways.

On each piece the circuit is linear, so the solver propagates it exactly and treats the end of a piece like any other event. Charge and flux have no jump there, energy balances to rounding with any number of pieces, and the periodic search includes the shift of these events. What is left is the distance between the lines and the true curve. It falls with the square of the number of pieces: for a ring with a 1 nF junction swinging from 1 V to 36 V, 16 pieces give the period within 2.4e-5 and the peak within 2.7e-4 of the closed form. Double the pieces to see what is left. The time of a run grows with the number of limits that it passes.

Not included: losses inside the capacitance (hysteresis of the output charge), remanence and hysteresis of a core, and mutual coupling of a winding that has a curve.

Both transistors of a half bridge put their capacitance in a loop with the supply. The voltage of the second one follows from the first, and the current of the source includes its charge.

### How the equations are found

For one conduction pattern the capacitor voltages and inductor currents are known, so the rest is a resistive network. Its solution gives the capacitor currents and inductor voltages, and with them `dx/dt = A x + b`. A capacitor that closes a loop adds its value to the charge matrix of the others. The resistive network does not depend on the capacitances, so phases that differ only in the piece of a capacitor share its solution. A group of nodes that only inductors reach has no current balance of its own; the derivative of that balance takes its place.

The conducting set follows Murty's rule for complementarity problems: change the first violated condition until none is left. A condition at its limit is decided by its first derivative beyond rounding, and an interrupted inductor current by the sign of the voltage impulse it makes. If the rule repeats a pattern, up to 4,096 patterns are compared one by one. If rounding leaves none that fits, the pattern whose failed values are within the rounding of the event search and move the right way is taken. Rounding is measured from the terms of each quantity, not from the largest value in the circuit, because milliohms beside picofarads make real slopes a hundred billion times smaller than the fastest possible one. A condition that is violated by more than rounding ends the interval at once, so it cannot pass unnoticed.

An inductor current below 1e-10 of its scale (up to 1e-9 in very stiff circuits) counts as zero when its path opens. The scale is the current that the inductor would carry if it held all the energy that the circuit stores at the start of the run, or the largest current since then. A large charged capacitor raises it: 1 µF at 50 V beside 1 µH drops up to 5 nA, and 10 mF at 400 V beside 10 nH up to 40 µA. The energy lost is below 1e-18 of the stored energy.

A passive network with constant sources cannot raise the stored-energy norm of `dx/dt`. That bounds how far an output can move, so the event search passes over quiet stretches also when a switch node is a million times faster than the pattern. States that never act on the output are left out of the bound, and the bound falls as fast parts of the output settle: from the exact value and slope after each step of the doubling map, the search goes on as long as the curvature that is left cannot reach the level.

## Method

The matrix exponential uses a Taylor series on a base step of norm at most 0.25 and repeated doubling. The map stores `exp(A h) - I`, so short steps keep their relative accuracy. States are balanced with powers of two, because `1/C` and `1/L` differ by many orders. Energy integrals are split at doubling times and measured from the state at each split, so a small ripple around a settled state keeps its accuracy. The periodic state is a direct solve with partial pivoting; it does not iterate over cycles.

## Piezoelectric port

`piezo_mode` builds the modes of a Butterworth–Van Dyke element with any number of motional branches, connected to a voltage source behind a resistance or left open. The element is the same `electra_ac::piezo::BvdLoad` that the AC port uses. Its motional currents are states, so the motion of each mode and the power it takes are available directly. `tests/piezo_transient.rs` checks the harmonics of a square-wave drive against the AC port and the energy of an open ring-down against the motional loss.

`BvdLoad::from_resonances` builds the element from a measured sweep (clamped capacitance, series and parallel resonance, motional resistance). `MotionalBranch::immersed` returns the same mode in a fluid from its loaded resonance and quality factor: the compliance stays and the inductance grows with the square of the frequency ratio.

### Bursts

`BurstResponse` gives what a shaped burst delivers to the element behind a source resistance. `electra_ac::piezo::burst` describes the commanded envelope; an element with a high quality factor follows it late and rings on after it. `first` starts from rest and `settled` includes the ringing of all earlier bursts. The carrier and its ramps are extra states of the linear network, so there is no time step. `motional` and `electrode` return the amplitude under a continuous carrier, the largest amplitude, the mean square relative to the continuous carrier and the time until the ringing falls to a tenth of the continuous level. Slew, limiting and droop of the amplifier are not included.

For a 5 kHz element with a quality factor of 50, a rectangular burst of 10 ms delivers 0.70 of its commanded mean square, and a burst of 1 ms with ramps of 0.5 ms delivers 0.098 of it.

## Events

`crossing` returns the first instant at which a linear output `c . x + d` changes sign. It scans the interval with one exact map. Where the output may reach the level, the step is written as a polynomial in the Bernstein basis and split until its coefficients settle the sign, so close pairs of crossings are not missed. Values below the rounding level of the terms that add up in the output, about 1e-13 of their size, count as zero. That level grows by a hundredth per scan step to cover drift in modes that keep their energy. An output that starts at zero, such as an inductor current at the start of a resonant transition, must first leave zero.

For a circuit built from parts, `run` and `periodic` do this for every diode, current limit and level. A passive network amplifies no error, so the rounding level there grows with the square root of the number of steps.

## Converter losses

`transient::power::Converter` holds a step-down or step-up converter with one inductor, and `steady` finds its periodic state at a load. It searches the duty cycle that delivers the load and reads the heat of the control switch, the rectifier and the winding from the exact currents of that period. The rectifier is a diode, or a transistor with dead times in which the body diodes conduct. With a diode the current can stop, and with a transistor it can turn around. The search begins at the duty cycle and the state that the mean voltages and the charge of a current pulse give, and ends where the load current is right within 1e-8 of itself, or of the ripple of the inductor if a transistor lets that turn around. An output that the load and the ripple of the inductor cannot empty within 100,000 periods counts as constant, since its own ripple is below 1e-5. A case takes about 35 µs with a diode at full load, up to 300 µs with a transistor at a light one, and about a millisecond if its dead times take a tenth of the period or more.

The edges are not simulated. Each one costs half of the product of its time, the switched voltage and the inductor current at the instant at which the transistor that carries it opens or closes. The charge of the gates and the own current of the control circuit add their power. Reverse recovery, output capacitance, core and alternating-current losses of the inductor and the resistance of the capacitors are left out.

At 12 V to 3.3 V, 2 A and 500 kHz with a diode, the input current differs from ngspice 42 by 0.02 %, and the peak, least and effective inductor current by less than 0.01 %. The duty cycle in discontinuous conduction matches the closed form of the lossless converter within 0.01 %.

## Switching times

`crossing` answers when an output changes sign while a mode runs on. A resonant transition asks the opposite question: for which durations does a node arrive at its level with the current that is wanted there? `Pattern::solve` finds them. A pattern is a chain of `Stage`s, each a mode with a constant duration plus shares of the unknowns, so a hold can fill what the other intervals leave of the period. A `Condition` is a linear output that must be zero at a boundary. The pattern starts from a given state, or from the periodic state that belongs to its durations, over the full period or with odd half-wave symmetry. States that only add up, such as the charge taken from a source, are named in `sums` and are left out of the periodic condition; a condition can use them, for example to make the net charge of a capacitor zero.

The search is Newton's method with exact slopes. The end of an interval moves with its duration at the rate `A x + b`, and the periodic state follows from the same maps, so no difference quotient enters. With fewer conditions than unknowns each step is the smallest change of the times. Conditions may repeat each other. An interval never gets a negative duration: it is held at zero and the other times move as close to the conditions as they can. `Timed` returns the durations, the state at every boundary and the slopes, which tell a controller how to correct the times from a measured miss.

Several patterns can meet the same conditions, because a ring reaches a level more than once. The result depends on the start values; take them from the lossless ring and check the durations. At a boundary where `Stage::clearing` sets a state to zero, conditions and returned states see the value before it. `reach` limits the change of an unknown per step.

## Limits

- `over` takes switching instants as inputs. For an instant that the state itself decides, such as a diode turning off or a comparator tripping, `crossing` returns the time and the caller ends the mode there.
- A search in a circuit takes at most ten million steps. A fast ring with almost no loss over a long interval can need more. The run then returns `CircuitError::Mode(ModeError::Interval)`.
- `crossing` returns `ModeError::Interval` when the horizon needs more than 1e8 steps of a quarter of the inverse balanced norm.
- Every element is linear within a mode. Represent a switch by its on-resistance, and a current limit by a limited switch.
- A pattern with a conserved quantity has no unique periodic state and returns `ModeError::Singular`. A pattern whose slowest decay per period is below the rounding level returns the same error. The test uses an estimate of the rounding error, not a bound, so close to that level it can err either way, most of all when capacitances or inductances span many decades. To test a pattern that close, compose it again with each interval split into two unequal parts and compare the two periodic states. Applying the map to the result is not a test, because the map carries the rounding error that produced the state.
- Rounding is relative to the larger of the start and end states.

## Verification

`crates/electra-circuit/tests/switched_circuit.rs` checks circuits built from parts: the piezo part against `piezo_mode`, a loop of three capacitors and a current-limited charge against closed forms, a buck converter in both conduction modes against its conversion ratio, stiff 48 V and 400 V converters against ngspice-42, and a flyback and 25 random circuits against their energy balance. The random circuits also check every diode and current limit at five points of each interval; the energy balance alone does not notice a diode that conducts backwards. `examples/switched/limited-pulser.cir` is a current-limited half bridge with clamp diodes, a series inductor and a two-mode element. Over three periods the voltages and currents stay within 3e-6 of full scale of ngspice-42 with 10 ps gate edges.

`crates/electra-circuit/tests/switched_modes.rs` compares a damped ring, a square-wave RC state and an RC charge with closed forms, checks that splitting an interval changes the result by rounding only, and checks that source energy equals dissipation in a periodic series RLC.

`crates/electra-circuit/tests/switching_times.rs` finds the time of a half swing of an LC node and the two times of a swing that starts with a boost of the inductor current, and compares them with closed forms within 1e-18 s. It checks a periodic transition against `crossing`, the returned slopes against difference quotients, and that spare unknowns change least. It also covers an interval that must vanish, repeated conditions, and the errors for patterns without a solution, with a singular periodic state or with invalid numbers.

`crates/electra-circuit/tests/burst_response.rs` compares burst waveforms, alone and in a train that overlaps, with ngspice-42 within 2e-4 V and 1e-5 A at 50 V drive. It checks the delivered figures against those of ngspice-47 and Xyce 7.10, and a burst that fills its period against the phasor of the AC port.

`SeriesRc::relax` and `SeriesRl::relax` are the one-state exponential solutions. `RcDriver` uses them, so its output does not depend on how often it is observed. `advance` remains the backward Euler step for convergence studies.

`crates/electra-circuit/tests/switched_regressions.rs` checks zero-drop diodes at rest and after a pulse, a slow rise in a stiff circuit up to a clamp diode, the periodic search from displaced starts, and the errors of circuits without a solution. `crates/electra-circuit/tests/timing.rs` checks `Pattern::solve` and `timing` workspace reuse.
