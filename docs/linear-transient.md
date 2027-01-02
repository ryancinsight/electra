# Transients of linear decks

`Circuit::transient` and `electra tran FILE` follow a deck of resistors, capacitors, inductors, independent and controlled sources over time. The deck asks for the run with `.tran TSTEP TSTOP [TSTART [TMAX]]`, or with a `tran` command in a `.control` block, which wins. Times can end in `s`.

```text
V1 in 0 PULSE(0 5 1us 10ns 10ns 5us 10us)
R1 in out 1k
C1 out 0 1n
.tran 0.1us 20us
```

The result holds the node voltages and the currents of voltage sources, inductors and E and H sources at every multiple of TSTEP from TSTART on, and at TSTOP.

## Sources

| Form | Meaning |
| --- | --- |
| `SIN(offset amplitude [frequency [delay [damping [degrees]]]])` | Holds its value at the delay until then. The frequency defaults to one cycle in TSTOP. |
| `PULSE(first second [delay [rise [fall [width [period]]]]])` | Rise and fall default to TSTEP and the width to TSTOP. Without a period the pulse comes once. A period that ends inside the pulse cuts it off. One below about 1e−8 of TSTEP or TMAX is an error, `TranError::Period`. |
| `PWL(t0 v0 t1 v1 ...)` | Straight lines between the points. The end values hold outside. Two points at one time are a step. |

The shapes are those of ngspice 42, except for a stated zero. A zero rise, fall, width or frequency is taken as written here, so `PULSE(0 5 0 0 0 1m 2m)` steps at its corners and `SIN(0 1 0)` stays at zero. ngspice puts the default in its place. A step at t = 0 comes after the start. A sample at a later step shows the circuit just after it.

## Start

The run starts at rest, with every source at the value it has before t = 0. The DC equations can leave quantities open. They have the values to which the circuit comes when its sources rise from zero:

- Nodes that only capacitors join to the reference hold no net charge. Two capacitors in series divide the voltage of a source by their values.
- A loop of inductors, or of inductors and sources, holds no net flux. Inductors in parallel share a current by the reciprocals of their values.
- A controlled source can take part in such a sum, as in an integrator of a transconductance and a capacitor.

The solver finds this state with implicit steps from zero that grow by a factor of eight. Such steps keep every open sum and let the other modes die out. A deck without `.tran` still reports a loop of inductors as an error, because the operating point has no unique currents. A current source into a node between capacitors, or a voltage across a loop of inductors, that is not zero at t = 0 leaves no state at rest. The run then returns `TranError::Unsteady` with the name of the node or the inductor. A deck with `uic` or `IC=` belongs to `parse_nonlinear`, whose transients start from these values without a state at rest.

## Method

The equations are `C x' + G x = s`. `G` is the [normalized DC system](modified-nodal-analysis.md), and each capacitor and inductor adds its value to `C`. A run stops at every corner of a source, so each step sees smooth sources.

A step uses a singly diagonally implicit Runge–Kutta scheme of order four with six stages, of the family that Kennedy and Carpenter describe in NASA/TM-2016-219173. It damps modes that are fast beside the step fully. Every stage has the same matrix, so a step size costs one sparse factorization, and the factors of the last eight sizes are kept.

Capacitors can join nodes to each other but not to the reference, as a coupling capacitor does. In a short step their storage is so large that the conductances of these nodes get lost in its rounding. The factors therefore take the sum of the current balances of such a group in place of one of them, and the differences of the potentials within the group. No storage is left in the sum. Powers of two then bring the rows and columns to one size.

An embedded solution of order three gives the error of each step. A step is halved until its error is within the `TransientAccuracy` for every capacitor voltage and inductor current: 1e−7 of the largest magnitude so far plus 1 nV or 1 pA by default. `Circuit::transient_within`, or `--rtol`, `--atol-volts` and `--atol-amps` on the command line, set another accuracy. The finest one is 1e−10, 1 pV and 1 fA, and a run refuses finer values. Steps never exceed TSTEP or TMAX. A long print step therefore costs no accuracy, and TMAX is not needed for it.

After a jump of a source four short implicit steps pass the charge that flows at once, and the last two lead back to the state and its slope right after the jump. They would damp a ringing that is faster than themselves. The result counts only when half their length gives the same to 1e−7, and they get shorter until it does. If rounding prevents that at every length, the result that came closest counts, if it agrees to 1e−6.

The current of a capacitor directly across an ideal voltage source follows the rate of the source and not the state. So does the voltage of an inductor in series with a current source. The stages have these rates to second order only, so a sample takes them from the sources, whose rates are known in closed form. This also covers a source that a charging current controls.

Every accepted step checks the current balance of each node and the voltage equation of each branch against the tolerances of the DC solvers.

## Evidence

- `tests/tran_exact.rs` compares with closed forms: RC, RL and RLC steps, two coupled tanks, time constants of 10 ns and 1 ms at a print step of 10 µs, sources across a capacitor and into an inductor, impulses of a sensed charging current, capacitors across a source that senses their own current, a damped sine that begins late, and pulses cut off by their period. The errors are below 1 µV and 1 µA for sources of 1 to 5 V, and below 20 µV for the tanks without loss over 20 periods of 3 V. A ringing with 700 periods in each print step keeps its amplitude and phase within 0.2 %.
- A coupled filter driven by a pulse train agrees with ngspice 42 within 10 µV of 4.3 V when the ngspice results at internal steps of 2 ns and 1 ns are extrapolated to zero.
- For a ladder of 30 sections with 10 Ω, 10 µH and 10 nF, driven by 5 V pulses over 300 µs and printed every 1 µs, the largest error of a node voltage is 0.05 µV after 2,535 steps with the default limits, and 137 µV after 715 steps with `--rtol 1e-4`. The reference is a run at `--rtol 1e-10`.

## Limits

- The output of a circuit without loss drifts in phase with the number of periods. After 170 periods of a tank the default limits left an error of 9 × 10⁻⁶ of its amplitude.
- A ringing that a jump starts and that has more than 100,000 periods in the next print step can be taken for one that has died out. TMAX brings the first steps after a jump down.
- A sample at a jump shows parts with a time constant below about 1e−6 of the step as settled. An RC element of 1 ps printed every 1 µs is charged in the sample at the jump itself.
- The accuracy holds for the voltages of capacitors and the currents of inductors. The current of a large capacitor can be less accurate if its voltage hardly changes.
- A voltage or current that is infinite for an instant, as at a jump of a source across a capacitor, does not appear in the samples. Its effect on the rest of the circuit does.
- Switches, diodes and transistors are outside this analysis. `transient::circuit` solves [switched networks](switched-linear.md) exactly between events, and `nonlinear::NonlinearCircuit` runs [semiconductor circuits](nonlinear-dc.md).

## Inductors that meet

Where only inductors and current sources meet, their currents have to add up to zero. The conductance that stands for an inductor in a step is the length of the step over its inductance, so in a step of 1e-16 s a remainder of one rounding of 1 A is a voltage of microvolts, and it grows as steps get shorter. The error of a step would then never fall below a fine accuracy. Electra keeps each flux as two numbers and gives what rounding takes from the currents of the sources back to the equations.

Evidence: two inductors with a current source between them, alone and coupled, follow the closed form within 30 µV, 0.1 µV and 1 nV for the three accuracies, with no more than a quarter of the steps rejected (`tests/inductor_cutset.rs`).

A loop of inductors and independent voltage sources has no conduction that takes flux away, so a period brings back the flux that it started with, and the equations of a periodic state do not tell the flux. `shooting_pss` then keeps that of the start, which is zero, or what `.ic I(L)` gives. If the sources in the loop have a mean voltage, its current grows with every period, and the analysis says so with the name of the inductor.
