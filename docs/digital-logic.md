# Digital logic

`electra-logic` simulates gates, flip-flops, latches and state machines event by event. Use it for control logic, dead times, counters and sequences, where the voltages between the levels do not matter. It is not coupled to `electra-circuit` yet, so the result has no slopes, loads or ringing.

## Parts

| Part | Meaning |
| --- | --- |
| `Logic::net`, `bus` | A net by its name, or a row of them. |
| `Logic::gate` | `Gate` with its inputs. The output is known whenever the unknown inputs cannot change it. |
| `Logic::flip_flop`, `latch` | Storage. A flip-flop has a setup and a hold time and can have a reset. |
| `Logic::clock`, `stimulus` | Sources with a fixed sequence. |
| `Logic::input` | A net that the caller sets during the run with `Simulation::set`. |
| `Logic::block` | A `Block`: a state machine in Rust that reads levels, sets outputs after a time, and can ask to be called again. |
| `Logic::pull` | The level of a net that nobody drives. |

A net is low, high, unknown (`X`) or not driven (`Z`). Several parts can drive one net. If they disagree, it is unknown.

## Time

Time has steps of 1 fs, so equal delays add up to equal times and a circuit always gives the same result. A delay has one value for rising and one for falling edges. A gate swallows pulses that are shorter than its delay. `Delay` can also pass all pulses on, as a line does.

Everything that happens at one instant acts together, and then the parts look at their inputs. Parts without delay repeat this at the same instant. After 10,000 rounds the run ends with `LogicError::Loop`, which names the nets that still change.

## Results

`Simulation::advance` runs to a time. `wave`, `edges` and `level_at` read the result, and `vcd` writes it for a viewer. `violations` lists each edge of a clock at which data changed within the setup or hold time, with the time that is missing. The output of such a flip-flop is unknown until the next good edge. How long a real one would take to settle is not simulated.

`Simulation::watching` keeps the waves of the named nets alone. Use it for long runs: memory then grows with the changes of these nets and not with those of the whole circuit.

`cargo run --release -p electra-logic --example logic_profile` measures the speed on registers that feed each other.

## Evidence

- All gates with up to four inputs at each of the four levels, against every completion of the unknown inputs.
- 300 random circuits with loops against a second simulator that computes each femtosecond.
- Counters, shift registers, latches, rings, shared nets, setup and hold times, and a half-bridge driver with dead time against their exact times.

## Open

Coupling to the analog solver, strengths of drivers beyond driven and not driven, Verilog or VHDL input, delays from a cell library, and removal and recovery times of a reset. See the [roadmap](https://github.com/ryancinsight/electra/issues/502).
