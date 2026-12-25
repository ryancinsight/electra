# Tolerance analysis of circuits

`tolerance::Study` varies the resistors, independent sources and gains of a circuit and reports what that does to chosen voltages and currents. It works on every circuit that [`NonlinearCircuit`](nonlinear-dc.md) solves, with or without devices. The device models themselves do not vary.

```rust
let divider = NonlinearCircuit::new(parse("V1 in 0 9\nR1 in tap 1k\nR2 tap 0 2k")?);
let mut study = Study::new(&divider, Default::default());
study.vary(&["R1", "R2"], percent(2.), Spread::Uniform)?;           // one array
study.vary(&["R2"], percent(0.1), Spread::Normal { deviations })?;  // mismatch
let tap = study.voltage("tap")?;
let samples = study.monte_carlo(1, 10_000)?;
let within = samples.share(tap, [volt(5.98), volt(6.02)]);
```

## Tolerances

- Each call of `vary` is one independent tolerance, relative to the nominal value. Parts of one call move together, and tolerances of one part add up. Together they stay below 100 %, so no value reaches zero.
- `vary_voltage` and `vary_current` give a source an absolute tolerance, as for an offset voltage of zero.
- `Spread::Uniform` fills the width evenly. `Spread::Normal` puts its ends at a number of standard deviations and draws values beyond them again.

## Analyses

| Method | Work | Result |
| --- | --- | --- |
| `sensitivity` | One solution and one of the transposed equations | Change of a probe over the relative change of each part |
| `extremes` | A few solutions for each end, for any number of tolerances | Least and largest value, with the corner of each |
| `corners` | 2ⁿ solutions, for up to 20 tolerances | Every corner |
| `monte_carlo` | One solution for each draw | Every sample, with mean, standard deviation, range, quantiles and yield |

`extremes` goes to the corner that the slopes point to and repeats this there. It is exact while each slope keeps its sign over the tolerances. `corners` settles any doubt. `extremes` names no corner where the nominal value is the extreme.

Every sample is a full solution that passes the checks of each node and source. Samples start from the nominal solution and its pivot order, or from resting devices if that fails, and each draw has its own random numbers. A seed therefore gives the same bits for any number of processors, and a longer run continues a shorter one. A circuit with several operating points, such as a latch, stays at the one next to its nominal solution.

## Verification

- Corners and slopes of a divider equal the closed forms of `DividerTolerance` and `DividerSensitivity` within 1e-13 V.
- Slopes of a two-stage amplifier agree within 1e-6 with differences of ngspice 42 [operating points](../examples/nonlinear/sensitivity.cir). The `.sens` analysis of ngspice is off by 1e-4 for the same circuit.
- Slopes of 16 voltages and currents by 12 parts of all seven kinds agree within 1e-7 of the largest slope with differences of separately read circuits.
- `extremes` equals the enumeration of 4,096 corners of a ladder and 128 of the amplifier.
- Mean and standard deviation of 40,000 draws agree with the exact moments of a uniform and a cut normal distribution within four standard errors.

## Speed

Monte Carlo run of a square grid in which every resistor varies, on a two-core machine with other work on it. The second column reads and solves a new deck for each draw.

| Resistors | New deck | Study |
| ---: | ---: | ---: |
| 21 | 20 µs | 1.2 µs |
| 280 | 340 µs | 51 µs |
| 2,640 | 5,300 µs | 830 µs |
| 29,800 | 47,000 µs | 17,000 µs |

`tolerance_profile` in the crate's examples prints both.

## Limits

DC only: there is no tolerance analysis of a frequency response or a transient. Tolerances of device parameters, distributions from a table and correlations other than parts that move together are not available. Decks have no cards for any of this.
