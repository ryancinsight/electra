# Synchronous switching supply

The routed two-layer coupon exposes a 5 V supply, PWM test contact and
output connector. The four-terminal switching-module interface connects
supply, return, control and switched output. Its output drives 100 µH in
series with a 10 µF capacitor and 5 Ω load in parallel. All seven footprints
are surface-mounted. The electrical model represents an ideal complementary
switching pole. It does not predict transistor losses, dead time, or thermal
performance for a particular physical switching module.

The [ngspice deck](../../examples/power/buck.cir) starts at zero stored
energy. Its pulse is high for 40% of a 100 µs cycle, with 1 ns ramps.
Electra advances the ideal switched system at 0.1 µs and samples inside
each phase, 20 µs and 70 µs into each of 20 cycles. The archive records
voltage, signed inductor and load current, source power and load power.
The 1–2 ms mean and ripple use the [existing ngspice 44.2 startup
reference](../../crates/electra-circuit/tests/power_startup.rs).

The [40-row reference trace](../../examples/power/buck-phase.csv) comes
from the ngspice-44 shared library shipped in KiCad 9.0.2 on Windows.
The run at 27 °C reports 20,823 adaptive time points. To regenerate,
run the original circuit and transient settings with these commands after
`run` and before `quit` in the deck's control block.

```text
set wr_singlescale
set numdgt=16
wrdata samples.dat v(out) i(L1) v(sw) i(Vsw)
```

Linearly interpolate the four exported columns at the 40 phase sample
times. SPICE's positive voltage-source current enters its positive
terminal, so delivered power is `-v(sw) * i(Vsw)`. The load uses
`i=v(out)/5 Ω` and `p=v(out)*i`. Each comparison uses the existing 2%
startup budget, with exact zero source power in the low phase.

The native desktop workflow installs the Rust `buck_trace` example and
`electra-fabrication` in a fresh prefix. Its `switching-supply-<OS>`
archive includes both input files, the reference and measured waveforms,
the DRC report, and the manufacturing package. The independent reader
checks 15 copper pad records, seven BOM designators and seven placements.
