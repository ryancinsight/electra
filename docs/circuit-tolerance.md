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

Sensitivities and the search for extremes are for operating points only. Tolerances of device parameters, distributions from a table and correlations other than parts that move together are not available. Decks have no cards for any of this.

## Which tolerance causes the spread

`Study::trial` takes samples for the shares of the tolerances in the variance of each probe (Sobol indices), for an operating point, a transient run or a small-signal solution. `Trial::causes` ranks the tolerances. `alone` is the share that goes if this tolerance is removed first, and `total` the share that stays if all others are removed. The difference is what the tolerance does only together with others. Each share has a standard error, and `change` tells how far the upper end of the tolerance moves the probe, by the slope between samples that differ in this tolerance alone. The estimates are those of Saltelli and others (2010) for `alone` and of Jansen (1999) for `total`.

A trial needs its number of rows times the number of tolerances plus two solutions. Rows with a sample that failed are left out. Look at `Samples::failures` before using the result.

Evidence: for a sum the shares equal the squares of the steps over their sum, and for a product also the common share equals its closed form, both within four standard errors. In 200 trials of 200 rows the true share lies within two standard errors in 93 % to 97 % of them.

## Delays for a delay graph

`Samples::bounds` gives the least and largest value of a probe, and `None` if a sample failed, since this sample may have been the worst one. `Samples::range` leaves failed samples out. With a probe from `Study::measure_time` and `Study::transient_corners` this is the range of a delay. Corners are the worst case where the delay rises or falls with each part over its whole tolerance. Check that with a Monte Carlo study.

## Memory and time of transient studies

A transient study keeps only the signals that its measurements read, and `NonlinearCircuit::transient_watching` does the same for one run. For a ladder of 200 nodes and 400 instants the largest heap of a study falls from 2.51 MB to 0.56 MB, and for 40 nodes from 549 kB to 144 kB. The residual of Newton's method takes the drop across each part once instead of once for each matrix entry. Studies of 8 to 200 nodes take 10 % to 16 % less time, with the same numbers of steps and with numbers of iterations that differ by less than 1 %. Both were measured on one computer with two processors, with one thread.
