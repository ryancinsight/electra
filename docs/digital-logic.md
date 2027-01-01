# Digital logic

`electra-logic` simulates gates, flip-flops, latches and state machines event by event. Use it for control logic, dead times, counters and sequences, where the voltages between the levels do not matter. `Mixed` runs it together with a circuit of `electra-circuit`, which adds slopes, loads and ringing.

## Parts

| Part | Meaning |
| --- | --- |
| `Logic::net`, `bus` | A net by its name, or a row of them. |
| `Logic::gate` | `Gate` with its inputs. The output is known whenever no values of the unknown inputs would change it. An unknown net at two inputs counts as two. |
| `Logic::flip_flop`, `latch` | Storage. A flip-flop has a setup and a hold time and can have a reset. |
| `Logic::clock`, `stimulus` | Sources with a fixed sequence. |
| `Logic::input` | A net that the caller sets during the run with `Simulation::set`. |
| `Logic::block` | A `Block`: a state machine in Rust that reads levels, sets outputs after a time, and can ask to be called again. |
| `Logic::pull` | The level of a net that nobody drives. |

A net is low, high, unknown (`X`) or not driven (`Z`). Several parts can drive one net. If they disagree, it is unknown.

## Time

Time has steps of 1 fs, so equal delays add up to equal times and a circuit always gives the same result. A delay has one value for rising and one for falling edges. A gate swallows pulses that are shorter than its delay. With `Delay::line` they pass, as on a line. After some seconds a `Time` is coarser than 1 fs. Delays stay exact then, but a time that the simulation returns can be a few femtoseconds late.

Everything that happens at one instant acts together. First the gates without delay settle, then flip-flops and latches without delay and the blocks, and at last everything that has a delay. A pulse of no length between gates therefore does nothing. Give flip-flops a delay if gates turn their outputs into clocks, because without one such a clock can see a pulse of no length. A flip-flop takes the data from before the instant of its clock edge, so zero-delay parts in the clock or the data cause no races. If this never settles, the run ends with `LogicError::Loop`, which names the nets that still change.

## Results

`Simulation::advance` runs to a time. `wave`, `edges` and `level_at` read the result, and `vcd` writes it for a viewer. `violations` has one entry for each flip-flop and check whose data changed within the setup or hold time, with the first instant, the number of edges and the largest time that is missing. The output of such a flip-flop is unknown until the next good edge. How long a real one would take to settle is not simulated.

`Simulation::watching` keeps the waves of the named nets alone. Use it for long runs: memory then grows with the changes of these nets and not with those of the whole circuit.

`cargo run --release -p electra-logic --example logic_profile` measures the speed on registers that feed each other.

## With a circuit

`Mixed::sense` lets a net follow a comparator on a voltage or current of the circuit, with or without hysteresis. `Mixed::drive` lets a voltage source follow a net, with a voltage for each level and a time for each edge. `Mixed::run` gives the samples of the circuit and the waves of the logic.

Each side takes its own steps. They meet where a comparator changes, where the logic has an event, and where an edge ends. The solver finds a comparator change before it accepts a step: if the step goes past the level by more than the allowed error, it is repeated with the length that ends there. The error of the time is therefore the allowed error of the signal over its slope, plus the error that the signal has gathered. At a jump of a source it is up to 1e-8 of the longest step, and more only where short steps have no solution, as with some nano-ohms between inductors. Use `TransientAccuracy::LINEAR` or finer where times matter. A signal that passes a level and comes back within one step is found if the curve through the step shows it.

Nothing is undone, and the logic never runs ahead of the circuit. A comparator without hysteresis whose own output pushes its signal back across the level can switch without end, and after a million changes within a sixteenth of the longest step the run stops with an error. Give it two levels, as a real one has.

`NonlinearCircuit::transient_controlled` takes any `Controller`, so a controller written in Rust can also work without `electra-logic`.

## Evidence

- All gates with up to four inputs at each of the four levels, against every completion of the unknown inputs.
- 300 random circuits with loops against a second simulator that computes each femtosecond.
- Flip-flops behind up to three zero-delay parts, pulses without length, and runs from event to event after 3,000 s.
- Counters, shift registers, latches, rings, shared nets, setup and hold times, and a half-bridge driver with dead time against their exact times.

- With a circuit: a relaxation oscillator over 14 periods, pulses shorter than the steps, the crest of a ring, a counter clocked by a sine, a blanking timer with an RC load, edges along a transmission line and a converter with a current limit, each against its solution in closed form.

## Open

Strengths of drivers beyond driven and not driven, delays from a cell library, and removal and recovery times of a reset. See the [roadmap](https://github.com/ryancinsight/electra/issues/502).
