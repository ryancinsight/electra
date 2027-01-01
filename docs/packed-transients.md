# Packed transient output

Use `transient_packed` for a linear circuit, a nonlinear circuit or a parsed nonlinear deck.
The arguments follow the corresponding `transient` method. The result owns one time vector,
one row-major voltage vector and one row-major current vector. Each set of names is shared
by the run. No casts or per-sample allocations are required for views.

```rust
use electra_circuit::parse;
let circuit = parse("V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.tran 1u 10u").unwrap();
let run = circuit.transient_packed().unwrap();
for sample in run.samples.iter() {
    let out = sample.volts.get("OUT").unwrap();
    println!("{} s, {} V", sample.time.into_base(), out.into_base());
}
let saved = run.samples.last().unwrap().into_owned();
drop(run);
assert_eq!(saved.volts.get("out").unwrap().into_base(), 0.5);
```

## Choosing an interface

- The owned `Transient` is a type alias for `TransientRun<Vec<TranSample>>`. Keep it for
  indexed mutation, constructing arbitrary rows, or changing the set of signals between rows.
  Existing `TranSample` and `Readings` fields use the layout introduced by #537.
- `PackedTransient` is `TransientRun<PackedSamples>`. Use `get(i)`, `first()`, `last()`
  or `iter()` to borrow rows by value. `volts[i]` and `amperes[i]` remain typed. Views
  cannot outlive the run. Use `into_owned()` on a view to save one row. Calling it on
  the run copies every value and temporarily holds both representations.
- `times()` supplies the row count even for an empty watch list. `voltages()` and
  `currents()` return the channel names and flat typed values. For a nonempty set of
  names the row stride equals its length. Skip zero-width channels before using
  `chunks_exact`.
- `transient_packed_within` accepts custom accuracy. Nonlinear circuits also provide
  `transient_packed_with_ic` and `transient_packed_watching`. Watched runs retain
  circuit order and validate requests like `transient_watching`. Tolerance studies
  use their existing measurement-specific selection and error handling.
- Both layouts support measurements, temporal logic and `RawFile::from_transient`.
  These operations can allocate series or exports. Iteration alone borrows values.
  Controller, continuation and periodic steady-state results still use owned rows.

## Reproduce the example

Run `cargo run --locked --release -p electra-circuit --example transient_profile -- 200`
and repeat with `200 packed`. The `200 deck` option still prints the ngspice input.

## Measure solver changes

The hosted comparison runs the same decks against the base and candidate. It checks
complete traces within each platform, including solver work. The 200-section ladder
runs with every output and again with just the far-end voltage and source current.
Both variants, the 220 kHz matching circuit and the coupled-inductor pulse
(`kpulse`) also compare against packed output on the base revision. The retained full waveform has the same precision and width.

The 220 kHz and coupled pulse measurements each use 32 blocks of four
64-solve batches. Each block runs
the base at both ends and the candidate in the middle, then reverses these roles
in the next block. Averaging each build's two batches balances linear timing drift.
The uploaded JSON includes the batches in execution order, paired means and the
11th, median and 22nd ratios. A lower ratio over 1.03 fails the comparison. Heap
runs use separate binaries and measure requested bytes, excluding allocator overhead.
