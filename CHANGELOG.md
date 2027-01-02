# Electra changelog

## Unreleased

- Circuit decks take `.if`, `.elseif`, `.else` and `.endif`, also in subcircuits, where each instance has its own branch (#491). Only the chosen branch counts, also for its `.param` cards, which ngspice reads from every branch.
- Verilog-A 0.1.0 candidate evaluates integer subexpressions before real assignment and recomputes dependent defaults and ranges after overrides (#557). Duplicate aliases and out-of-range conversions are errors. When constructing unpublished IR directly, retain the default and range expressions and handle `ParamBoundVal::Integer`.

- Verilog-A preserves directive line counts and continued escapes, scans multiline calls in linear time and retains representable slopes above a negative exponential clamp (#556, #559).
- Verilog-A 0.1.0 candidate reuses bounded interpreter storage, corrects directional derivatives and clears failed outputs. Instantiation diagnoses clock-dependent `$abstime` until solver time is available. Exhaustive matches on the unpublished IR must handle `Op::ScaleNoise`.

- Verilog-A now diagnoses empty or malformed token streams, ambiguous declarations, unsupported attributes and real literals outside the binary64 range (#524, #525). Scale suffixes round once. Unary operators bind before power and chained powers associate left to right. To preserve the previous grouping, write `-(a ** b)` or `a ** (b ** c)` explicitly. The compact-model parser accepts up to 64 nested statements and operators combined.

- Graph 0.1.0 (new, not published) orders dependencies, finds loops and blocks, and gives the exact range of the time between two events of a delay graph. It also projects graphs of causes with hidden variables, selection and feedback to ancestral graphs, and finds from independences what such graphs share. See [Graphs](docs/graphs.md).
- Quantum 0.1.0 (new, not published) solves gate circuits without noise and with relaxation and dephasing, and gives their depth and schedule. See [Quantum gates](docs/quantum-gates.md).
- Logic 0.1.0 (new, not published) simulates gates, flip-flops, latches, clocks and state machines event by event in steps of 1 fs, with unknown and undriven levels, setup and hold checks and VCD output. `Mixed` runs it together with a circuit. See [Digital logic](docs/digital-logic.md).

## AC 0.17.0 · Board 0.14.0 · Board Field 0.19.0 · Circuit 0.21.0 · Review 0.6.0

- `parse_nonlinear` reads `IC=` of capacitors and inductors and `uic` of `.tran` and the command `tran` (#491). Such a run starts from these charges and currents, or the voltages of `.ic`, and from zero for all others, lines and the charges of devices among them. Values that contradict each other or a source share their charge or flux. `IC=` without `uic` is an error of the transient. In Rust, `InitialConditions` has `without_operating_point` and `with_capacitor_voltage`, and two more public fields.
- Circuit adds the ASM-HEMT model and LEVEL=101 cards (#583). The model uses the common instance scale once for both Z and M cards.
- Circuit rejects modal steps whose endpoint rounds back to the current instant. Use a step large enough to advance the clock. A rejected step preserves the previous state and channel time (#612).

- **Breaking.** Use Aequitas 0.14.6 for the electrical boundary. Supply acoustic impedance to stack loads, electrical impedance to terminations and typed pressure-to-voltage or voltage-to-pressure transfer values. Use SheetResistance for guard rings and Aequitas length and field units for board spacing. Upgrade Review with its providers to preserve Rust type identity.
- **Breaking.** Construct detector quantities with Aequitas units. Use mu_tau_e and mu_tau_h for mobility-lifetime products. Recheck pulser settings against the typed slew, dwell and output current constraints.
- The nonlinear parser borrows local winding names and reuses expanded passive cards. Ordered disjoint pairs bypass graph construction. Coupled groups still undergo passivity checks.
- AC adds constrained adaptive matching, typed MEMS capacitance and dielectric power, and loaded piezo stack analysis. Passive matching rejects invalid measurements and retains representable extreme-scale solutions.
- Circuit validates sampled drives and edge timing, checks finite-gain feedback feasibility, integrates receiver noise and reports detector energy width. See [adaptive ultrasound](docs/adaptive-ultrasound.md) for migration and qualification.

## Board Field 0.18.1

### Fixed

- Board Field requires Board 0.13.2, the first release with the stackup module. Update both together if a lockfile still selects Board 0.13.1. The rise-time calculation retains the substrate contribution when effective permittivity rounds to one (#538).

## AC 0.16.0 · Board 0.13.2 · Board Field 0.18.0 · Circuit 0.20.0 · Review 0.5.0

### Breaking

- For `Photodiode`, replace `dark_current` with `surface_dark_current` and `bulk_dark_current`. Assign the previous value to surface current and zero to bulk to preserve the old unmultiplied dark term. Only the bulk term sees avalanche gain. Pass typed `Power` to `photocurrent` and handle `PhotodiodeError` from both `gain` and `photocurrent` (#584).
- Add `edge_convection: None` to `MultilayerThermalSpec` literals for the previous lateral boundary. Allow type inference for the channel parameter of `ModalPiezoArray::step` and `run`, or specialize method references with the channel type.


- **Breaking.** AC modal displacements are now `Length<Complex64>`. Read the complex metres with `into_base()`. Upgrade Board Field with AC to keep the same Rust material types.
- **Breaking.** Board Field `ampacity_check` now uses the layer count of `Board<GridSpec>`. For other board scales choose `ampacity_check_with_layers` or `ampacity_check_uniform`. Review foil losses and internal trace widths after the Dowell and layer corrections.
- **Breaking.** Use `Instant` for modal readouts, drive samples and load-channel timestamps, `Time` for durations and `ElectricalImpedance` for the Thévenin source resistance. Convert instants to offsets with `into_time()`.

### Added and changed

- AC includes matching networks and piezo stacks. Board adds typed stackups, IPC-2581 export, guard-ring checks and shaped clearances. The high-speed reference margin checks whole traces against adjacent layers, excluding same-layer pours. Circuit adds detector and ultrasound signal paths, JFET cards and frequency-domain port analyses.
- Fixed and array piezo steps reuse the same impulse response for the electrical solve and final mechanical state. `FixedModalElement` keeps it on the stack. `ArrayStepWorkspace` reserves one reusable response per mode across all elements. Use `step_into` with `UnloadedChannel` or `RadiationImpedanceChannel` to avoid per-step allocations. Custom channels can override `evaluate_loads_contiguous` to bypass the compatibility copy (#565, #585).

- **Breaking.** When constructing `ModalStepOutput` or `ElementAcceleration`, supply `modal_velocities` in mode order and their sum as `surface_velocity`, both in m/s. Use `..` in patterns that ignore the new fields. Prefer the velocities from `ModalElement::trial_step`. The radiation channel now uses those velocities directly and restores the committed time on rollback (#566, #581). Standalone channels commit on any strict advance. Impulse integrals preserve the response of strongly overdamped ramps and undamped near-period steps.
- Circuit adds the native `BsimCmg` multi-gate model, `LEVEL=72` netlists and optional self-heating (#561). [Tests](crates/electra-circuit/tests/bsimcmg.rs) cover four geometries, terminal derivatives, noise and circuit analyses. The deck applies multiplicity once and rejects conflicting named levels. Current and Ward–Dutton partition share the transport law. Thermal Jacobians respect the temperature clamp and invalid noise bias returns an error (#572). External compact-model equivalence remains a separate qualification under #433.
- Circuit preserves explicit plugin noise names when a generated flicker name would collide (#556, #559).
- Board ignores zero-length antenna segments and emits KiCad net IDs without wrapping or assigning an absent net to a real one.
- Review exposes Circuit types. Upgrade both together for `review_ideals` and the switching checks.
- Workspace Verilog-A users import `electra_va_circuit::VaCompactPlugin`. The adapter and its native parity tests stay in the workspace pending separate compiler qualification.

- Circuit adds `CompactModelPlugin::try_noise_sources`. Fallible plugins should return `None` for invalid states and `Some(Vec::new())` only for valid silence. Existing infallible plugins keep their implementations. The noise solver checks density and integral range. Load and stored charge share one [validated evaluation](docs/verilog-a-evaluation.md#6-voltage-only-execution).
- Circuit adds [packed transient output](docs/packed-transients.md) with borrowed rows, contiguous typed values and shared signal names. Studies use it internally. Existing owned transient methods remain available (#512).

- Transients no longer stall where only inductors and current sources meet. Each flux now keeps the part that its rounding leaves out, so the currents cancel to about 32 digits instead of 16. A run with `TransientAccuracy::LINEAR` that took over five million iterations takes 352 (#488).
- After a corner of a source, a run also tries longer first steps if short ones have no solution, as with a resistance of some micro-ohms between inductors, and takes one that meets the accuracy.
- Transients and shooting take the sum of the current equations for each set of nodes that only inductors, current sources and ties lost to rounding connect to the rest. Everything inside the set, as a tiny resistance or the charge of a diode, cancels there and is never added to the small conductances of the inductors. Short steps then have a solution at every accuracy (#517, #573), and a sample at a jump shows fast charges before they move (#523). Diodes that are on between inductors took minutes, or ended with an error, at `TransientAccuracy::LINEAR` and `FINEST`.
- Shooting finds the periodic state of circuits with loops of inductors and independent voltage sources. Such a loop keeps the flux of the start, which takes the place of the equation that the period leaves open. `.ic I(L)` or `shooting_pss_with_ic` gives another flux, and a mean voltage in the loop is an error with the name of the inductor (#489).
- Circuit ranks tolerances by their share in the spread of a result, with errors (`Study::trial`, `Trial::causes`), for operating points, transients and small signals. `Samples::bounds` gives a range only if no sample failed. See [Circuit tolerance](docs/circuit-tolerance.md).
- Circuit keeps only the needed signals of a transient in studies and with `NonlinearCircuit::transient_watching`. Transients of circuits with devices take about 5 % to 16 % less time.
- Edges of sources that are shorter than a step of the solver keep their shape on transmission lines. They arrived bent, with up to 14 % of their height off in the middle (#536). Long runs with lines no longer keep waves that are older than the delay.
- Each corner of a wave ends a step where it arrives at the end of a line, with all its reflections. Before, only the first 256 corners of the sources counted, and none of a controller. A port with resistors alone follows what arrives within the accuracy (#539). An output at the very instant at which a jump arrives shows the value after it, as at a jump of a source.
- Transients of circuits with devices also start where a source senses the current of an inductor in a loop (#492).
- Lines (`T`, `O`) and measured n-ports work in noise, harmonic balance with one and two tones, transfer function, sensitivity and distortion analyses too. Those with losses have the thermal noise of a passive part at the temperature of the analysis, labeled `<name>:th` (#490).
- Sensitivity and distortion sweeps keep the order of elimination and solve forward and transposed with the same factors. 120 frequencies of an RLC ladder with 200 sections take 8 times fewer instructions for sensitivities, and 31 take 5 times fewer for distortion.
- `parse_nonlinear` reads `J` cards with `NJF` and `PJF` models: the channel of Shichman and Hodges, both gate junctions with their charges, `RD`, `RS`, area, noise and the laws of the temperature of ngspice (#491). `B` other than 1, `ISR`, `ALPHA`, `NLEV=3` and `LEVEL=2` are refused. The current of the gate belongs to the parts `J1#gs` and `J1#gd`.
- `parse_nonlinear` reads `M`, `SCALE`, `TC`, `TC1` and `TC2` of resistors, capacitors and inductors, `VALUE`, `VOL`, `CUR` and `TABLE` of `E` and `G` sources, `POLY` of `E`, `F`, `G` and `H` sources, `table(x, x1, y1, …)` in the expressions of B, E and G sources, `.func` and `.global` (#491). A `.func` in a subcircuit holds there alone. `alter` keeps the factors of a part. Fields without a meaning here, such as `TEMP` of one part, are refused by name.
- Circuit reads decks in 6 % to 8 % less time.
- Circuit has `NonlinearCircuit::transient_controlled`: a `Controller` reads comparators on voltages and currents and drives voltage sources during a transient. The run stops where a comparator changes, within the accuracy.
- **Breaking.** `Transient` is now the alias `TransientRun<Vec<TranSample>>`. Keep `Transient` for owned samples. Use `TransientRun<S>` for signatures generic over storage and `PackedTransient` for contiguous output. Code that requires a struct declaration should refer to `TransientRun`.
- **Breaking.** `TranSample::volts` and `amperes` are `Readings`, which keep the names once for a run. The most memory of a run with many signals falls to half or less. Iterating over a reference gives `(&str, value)`, `readings[i]` the value alone, and `readings.get("out")` a value by its name.
- **Breaking.** `StudyError` has the new variant `TooManySamples`. Add it to matches without a wildcard.

## AC 0.15.0 · Board 0.13.1 · Board Field 0.17.0 · Circuit 0.19.0 · Review 0.4.0

[Release decision](docs/release-cohort.md) · [Registry evidence](https://github.com/ryancinsight/electra/issues/518)

### Added

- AC exposes reciprocal fixture extraction from independent short, open, load and thru measurements. Wire bundles include twist, shielding and pitch selection.
- Circuit includes ideal inputs, clock measurements, winding analysis and an external PSP103.6 reference replay. Review exposes the ideal-input checks.

### Fixed

- Circuit applies a common terminal bias correction, classical intrinsic density, long-channel pinch-off, polarity-specific mobility and velocity saturation, and terminal injection slopes for channel thermal noise. It also includes intervening coupling, transient initialization, dimensional expression and device evaluation fixes.
- AC checks finite results and avoids cancellation in network calculations. Board tightens geometry, layer spans, grids and audit input bounds.

### Breaking

- Upgrade AC, Board Field, Circuit and Review together when exchanging Rust types between them. Board Field accepts AC 0.15 types. Review uses Circuit 0.19 and Board Field 0.17. Keep Schematic 0.9.24 and Network 0.12.2.
- Requalify prior PSP103 results, including surface potentials at the effective transport endpoints. Use TYPE=1 or −1. Positive XCOR and active THESATB must preserve positive bias factors over the conditioned domain. Signed THESATG and THESATB have lower limit −0.5, THESATB has upper limit 1. With MUE the default THEMU is 1.5. Use explicit ETAMU to override the polarity default. Keep Electra BETN in A/V². See [reference conversion and scope](docs/osdi-evaluation.md#4-psp103-qualification).

## AC 0.14.0 · Board 0.13.0 · Board Field 0.16.0 · Circuit 0.18.0 · Review 0.3.0 · Schematic 0.9.24

The versions below identify the coordinated source changes since the preceding crates.io releases. Check the [release record](https://github.com/ryancinsight/electra/issues/443) for publication and downstream qualification. Network stays at 0.12.2.

### Fixed

- AC recovers a device at a transmission zero from either side of a transmitting fixture. It validates public Touchstone tables and mixed-mode reference pairs before transforming them, rescales overflowing reference sums, and rejects late v2 headers, incomplete data and mismatched declared counts. See [#464](https://github.com/ryancinsight/electra/issues/464), [#466](https://github.com/ryancinsight/electra/issues/466), [#467](https://github.com/ryancinsight/electra/issues/467) and [#468](https://github.com/ryancinsight/electra/issues/468).
- AC resolves small singular-value splits around unity and rejects unresolved cancellation in fixture and immittance inversions ([#475](https://github.com/ryancinsight/electra/issues/475)).
- Board rejects duplicate or ambiguous DRC data, stages valid reports before replacement and prevents output from replacing the board. Canonical path checks apply everywhere. Unix also checks device and inode for hard links. Other systems replace a distinct hard-link directory entry without writing through it ([#471](https://github.com/ryancinsight/electra/issues/471), [#473](https://github.com/ryancinsight/electra/issues/473)).
- Board omits the entire automatic seven-feature template when the physical discs cannot fit at export precision. Check `mechanical_features` before relying on automatic mounting. Routing masks now translate with the board ([#474](https://github.com/ryancinsight/electra/issues/474)).
- Circuit rejects indefinite winding energy even at a singular pivot and evaluates mutual-inductance derivatives across disparate scales ([#472](https://github.com/ryancinsight/electra/issues/472), [#476](https://github.com/ryancinsight/electra/issues/476)).
- Schematic corrects KiCad bus matching, including single-net taps, without changing public signatures. Recheck connectivity and generated `NC_#` labels when opening projects with colliding names.
- Circuit corrects loop-gain crossing detection and switching interval overlap. Recompute previously derived stability and timing margins.
- Resource measurement waits for group exit after a denied macOS existence probe. Persistent denial still fails at the deadline ([#470](https://github.com/ryancinsight/electra/issues/470)).

### Added

- Circuit includes measured n-ports, RF port sweeps, loop-gain analysis, compensator design, compact models and mutual inductance cards. See the [capability matrix](docs/parity-gap-analysis.md) for the qualified domains.
- Board and Board Field extend routing, verification and physical analysis. Review consumes the updated circuit and board reports.

### Breaking

These pre-1.0 compatibility changes already exist in the source compared with the previous published packages. Update direct dependencies together when passing types between crates. See the [decision and migration basis](docs/release-cohort.md).

- **AC 0.13 → 0.14**. Supply the physical quantity type to `IbisTriple<Q>` and use dimensioned values for table entries. Initialize `BeamLoad.axial_force` with the signed axial load. Replace the three `MixedMode4P` methods ending in `_db` with `differential_insertion_loss`, `differential_return_loss` and `mode_conversion`. Read the returned levels in the intended unit. Invalid tables or tolerances cannot certify passivity. Supply ordered, finite data and consistent references. Read Z and Y results as `ElectricalImpedance<Complex64>` and `ElectricConductance<Complex64>`, and vertical bathtub samples as `Dimensionless`. V2 files need a complete header and final `[End]`.
- **Board 0.12 → 0.13**. Account for `DrcReport.schematic_parity` in constructed reports and acceptance decisions. Prefer the KiCad JSON parser and `passes()`. Use `Nm` for `grid_nm` on placement, drill, Gerber and package summaries. Thermal relief omits the solid-connection `yes` token. A 10 mm square uses a 2 mm mounting inset. Spacing uses edges, so two 0.6 mm vias separated by 3 mm leave 2.4 mm. Empty JSON reports a parse error. Recheck DRC after importing a design.
- **Circuit 0.17 → 0.18**. Use `NoisePoint.output` and `input` in place of the two raw PSD fields. Match `InputNoise` to distinguish voltage and current. Replace `noise_sweep_with_flicker` with `noise_sweep_with` and `AddedNoise`. Consume the solver's `Transient.stats`, handle `NonlinearError::UnboundedJunction` and `StudyError::IncompatibleProbe` in exhaustive matches, and pass `Instant` for campaign timestamps. Durations remain intervals. Use `CircuitState<STATES>` for rest, run and restart, and `[Instant; 2]` for stops. Contributions use `VoltageNoisePsd`. Pole and zero values use `AngularFrequency<Complex64>`, their Hz accessors return `Vec<Frequency<Complex64>>`, and DC gain uses `Option<DcGain>`.
- **Board Field 0.15 → 0.16 and Review 0.2 → 0.3**. Rebuild callers with the matching AC, Board and Circuit dependencies. In particular, pass Board 0.13 objects into field and review APIs, and Circuit 0.18 objects into switching reviews. Inspect typed quantities and updated result fields before reusing serialized or exported data.
