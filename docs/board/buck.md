# Synchronous buck qualification

The buck fixture is a routed, ideal complementary half-bridge: `VIN` (5 V)
and `GND` feed the high- and low-side pole, the pole midpoint is `SW`, and
`SW` drives the `100 uH` inductor into `VOUT`. A `10 uF` capacitor and `5 ohm`
load are both connected from `VOUT` to `GND`. The board must retain those nets
at every component pad; a disconnected pad or a net-name substitution is a
failed fixture, even if KiCad DRC reports no violations.

The electrical deck is [buck.cir](../../examples/power/buck.cir). Its ideal
switch is high for 40% of each 100 us period. The production typed transient
model is `electra_circuit::transient::power::SynchronousBuck`, exercised by
the runnable [`buck_trace`](../../crates/electra-circuit/examples/buck_trace.rs)
example. The example prints one record per phase boundary with signed
inductor current, load current, source power, and load power, then qualifies
the final millisecond against the independent ngspice 44.2 trace (`1.999998 V`
mean and `1.876973 V` peak-to-peak ripple, 2% relative bound).

## End-to-end runner

From the repository root, run the typed trace first:

```text
cargo run -p electra-circuit --example buck_trace
```

The board runner must then invoke KiCad 9.0.2's `kicad-cli pcb drc` on the
saved board, invoke `electra_pcb.fabricator.export` with that same board, and
feed the resulting package to `electra-fabrication verify`. The runner records
the DRC JSON, fabrication readback, board/deck/model provenance, and the typed
trace output in the run-output root. It fails if any required `VIN`, `SW`,
`VOUT`, or `GND` pad is absent, disconnected, or assigned to another net.

The committed routed fixture and runner are:

```text
set KICAD=C:\path\to\kicad-portable\bin
set PYTHONPATH=integrations\kicad-board
%KICAD%\python.exe integrations\kicad-board\verify_buck.py integrations\kicad-board\fixtures\buck.kicad_pcb --kicad-cli %KICAD%\kicad-cli.exe --reader target\debug\electra-fabrication --output run-output\buck
```

The output directory is a run artifact and is not committed. The runner checks
pad-to-net membership and track connectivity before DRC, then performs the
independent Gerber, plated-drill, BOM, placement, and fabrication readback
through the existing `electra_pcb.fabricator.export` path.
