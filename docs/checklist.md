# Electra release checklist

**Next target · electra-va 0.1.0** (first publication pending)

**Verified releases at 865e928** · AC 0.15.0, Board 0.13.1, Board Field 0.17.0, Circuit 0.19.0 and Review 0.4.0. Schematic 0.9.24 and Network 0.12.2 remain unchanged.

- [x] [patch] Audit the locked dependency edges, remove unused permissions and check the strict diagnostic against the actual graph.
- [x] [minor] Compare 52 PSP103 device cases and four circuits against ngspice-47 using the [trusted reference](osdi-evaluation.md#4-psp103-qualification).
- [x] [minor] Recover both reciprocal fixtures and a held-out DUT over 401 independent ABCD samples. Reject ambiguity and replay all standards.
- [x] [minor] Verify independent reviews, integrated CI, package rebuilds, release order and fresh consumers. All five archives match local rebuilds byte for byte. See the [registry receipts](https://github.com/ryancinsight/electra/issues/518#issuecomment-8279524645).

### Verilog-A qualification

- [x] [patch] Diagnose malformed token streams and preserve expression semantics through the [public frontend](../crates/electra-va/tests/frontend_contract.rs) (#524, #525).
- [x] [patch] Verify derivatives (#526) and bounded VM reuse (#549) with the [external probes](verilog-a-evaluation.md#6-voltage-only-execution) and both dispatch paths.
- [x] [minor] Propagate checked noise failures (#550) and reject unsupported clock dependence (#551) before simulation.
- [ ] [patch] Reconcile constant and runtime integer division (#557) and resolve the remaining frontend review (#556).
- [ ] [major] Decide plugin label lifetimes (#553) and qualify the VA provider before the breaking Circuit cohort (#538).

The milestone checklist below measures the historical v1 acceptance fixtures. Its percentage does not establish current package availability or competitive parity.

[Atlas v1 dependency backlog and release checklist](atlas-v1-handoffs.md)


Use the checkboxes for evidence state. The [design evidence](design-evidence.md) gives sources, study limitations and the reference workflow for each added gate. The [backlog](../backlog.md) owns feature scope and dependencies. Each release inherits the qualified earlier cases. Numerical thresholds below are proposed fixture-specific limits for double precision unless explicitly marked as observed. Each comparison records units, sign convention, fixture revision and expected result. Archive the baseline before acceptance.

<a id="v01"></a>
## 0.1 · DC network foundation

Workspace 0.9.16 shares CSR cursor assembly across compact and machine-word offsets. The independent review matched 0.9.15 across 47,294 prepared solves and checked 4,096 streams through the public machine-word cursor. All three published consumer tests passed. [CSR measurements](resource-budgets.md#compact-csr-row-cursors-in-0916) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47892728423)

Workspace 0.9.15 reuses the independent DC right-hand-side buffer for conservation. The independent review matched 0.9.14 across 47,294 prepared solves and 104,776 callback snapshots, including the replay with forced machine-word indices. All three published consumer tests passed. [Workspace measurements](resource-budgets.md#reused-dc-workspace-in-0915) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47883900947)

Workspace 0.9.14 reuses the physical result on independent DC networks and preserves per-sweep callback behavior. The independent review matched 0.9.13 bit for bit across 31,496 prepared solves. All three published consumer tests passed. [Solver measurements](resource-budgets.md#stationary-dc-sweeps-in-0914) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47873778949)

Workspace 0.9.13 prepares independent rows without CSR offsets and preserves the first floating-node diagnostic. The independent subagent replay matched 0.9.12 across 8,192 cases, and all three published consumer tests passed. [Preparation measurements](resource-budgets.md#independent-network-preparation-in-0913) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47861650349)

Workspace 0.9.7 verifies branch order, stored conductance bits and relaxation parity across both internal index widths. The 2,048-network replay matches 0.9.6. [Memory and timing results](resource-budgets.md#compact-network-topology-in-097)

- [x] Aequitas carries voltages, currents, resistive impedances, conductances, hydraulic pressures/flows, residuals and tolerances through assembly and solve. Run three compile-fail cases for a voltage/current probe, a wrongly dimensioned tolerance and a hydraulic/electrical mismatch, plus the typed power calculation.
- [ ] [patch] Pass `python3 scripts/check-dependencies.py --strict-transitive`. The current graph inherits `libm 0.2.16` and `typenum 1.20.1`. The default audit permits these two inherited packages. Coordinate the remaining work with [Aequitas](https://github.com/ryancinsight/aequitas/blob/main/backlog.md) and [Eunomia](https://github.com/ryancinsight/eunomia) under [#519](https://github.com/ryancinsight/electra/issues/519).

- [x] Execute the divider, unbalanced bridge, parallel branches and reversed source tests. The 9 V divider gives 6 V at the tap, supplies 3 mA and balances power to 1e−15 W. The bridge gives 6/13 V and 5/13 V at the free nodes.
- [x] Solve the two-load rail and recover 4.97 V and 4.95 V within 1e−10 V. Check every free node using absolute 1e−12 A plus relative 1e−10 times its sum of absolute incident currents and prescribed injection. Return an error on floating islands or nonconvergence.
- [x] Check both fixed-end orientations, free–free and fixed–fixed stamps, signed pressure/flow and separately anchored components. Replay the candidate patches through the original CFD matrix and board IR-drop tests, including bit stability. See the [integration evidence](../integrations/README.md).
- [x] Verify formatting, Clippy, docs, workspace tests, the CLI entry point and the locked direct-dependency and inherited-closure audit locally.
- [x] Establish a shared source/package revision, register the member in Atlas, merge each consumer switch with a clean resolved lockfile, and retain the package/install and host CI receipts. Both consumer defaults and Atlas select the verified Electra 0.9.4 revision. The package verification and Windows install replayed the same source. [Pinned consumers](../integrations/README.md#source-pinned-consumers) · [Package and install receipts](../integrations/README.md#checking-the-release-archives)

<a id="v02"></a>
## 0.2 · General DC and netlists

Workspace 0.9.20 sizes the reusable MNA basis to small point budgets. The independent review matched 0.9.19 across 27,720 deck and budget combinations and verified the total step budget for cold retries and correction. All three published consumer tests passed. [Workspace measurements](resource-budgets.md#budget-sized-mna-krylov-bases-in-0920) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47937552653)

Workspace 0.9.19 shares the indexed CSR cursor across MNA rank assembly and DC topology. The independent review matched 0.9.18 across 1,253 controlled-source decks, 2,802 sweep samples and 47,294 prepared DC solves. All three published consumer tests passed. [Offset measurements](resource-budgets.md#compact-mna-assembly-offsets-in-0919) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47930229790)

Workspace 0.9.18 packs saved MNA pivot metadata when worst-case fill-in fits in 32 bits. The independent review matched 0.9.17 across 1,253 controlled-source decks and 2,802 sweep samples. Four large circuits exercised both sides of the pivot-width cutoff. All three published consumer tests passed. [Pivot measurements](resource-budgets.md#compact-mna-pivot-ends-in-0918) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47925500308)

Workspace 0.9.17 shares the compact indexed coefficient used by MNA rank assembly and DC adjacency. The independent review matched 0.9.16 across 1,253 controlled-source decks and 2,802 sweep samples, including a forced machine-word run. All three published consumer tests passed. [Rank measurements](resource-budgets.md#compact-mna-rank-coefficients-in-0917) · [Registry and consumer evidence](https://github.com/ryancinsight/electra/actions/runs/47902890820)

- [x] Reproduce an eSim-style subcircuit with two parameterized instances. Check every voltage and branch current against a flat deck and closed form. A time-valued resistor override identifies its instance, parameter and conflicting units. [Example and results](hierarchical-netlists.md)
- [x] Verify the full MNA ideal-source blocks. Check original-node current imbalance in amperes and individual ideal-source voltage error in volts, including zero-diagonal and disparate-scale cases. [Qualification](modified-nodal-analysis.md)

- [x] Check floating independent voltage sources, source reversal, a zero-volt probe, branching source trees, floating islands, incompatible voltage loops and nonunique source currents. Verify original-node KCL at each accepted point. Complete the 20,000-source chain with iterative traversal.
- [x] Compare all node voltages and individual device currents against exact rational MNA on 32 circuits in two deck orders. At 1e−14 A absolute and 1e−13 relative solver tolerances, all probes meet 1e−9 relative plus 1e−10 V or 1e−12 A absolute. At the default KCL limits, 12 of 2,368 probe comparisons exceed this stricter gate. [Verification and performance](floating-sources.md)
- [x] Qualify E/G/F/H with analytical gains, signed branch currents, negative feedback, scoped controls and singular zero-drive cases. All 18,432 controlled-source probe comparisons passed per tolerance setting across flat and hierarchical decks. [Qualification and allocation measurements](controlled-sources.md)
- [x] Sweep independent current sources and ground-referenced voltage sources in both directions using the CLI and typed API. Match the 2/3 divider gain, signed source currents and a 25-point bridge against its two-equation solution. Verify decimal endpoints, nondivisible ranges, numerical failures and nominal-bias isolation.
- [x] Reuse one compiled topology and bounded workspace per sweep. Validate each point against the original physical conservation criterion. Measure elapsed time and peak live solver heap for 101 points at 100, 1,000 and 10,000 free nodes. See the [fixture and results](dc-transfer.md).
- [x] Parse case-insensitive T/G/MEG/K/M/U/N/P/F scale factors for part and sweep cards. Reject bad units, source types, ranges, trailing fields and duplicate controls with a one-based deck line.
- [x] Test hierarchical name collisions, lexical parameter scope, cross-file diagnostics and qualified sweeps. Verify 4,096-level traversal, empty-subtree pruning and rejection of unrepresentable expanded device counts. Compare all probes on 64 hierarchical decks to exact rational MNA at the qualification tolerances. [Evidence](hierarchical-netlists.md)
- [x] Demonstrate scaled indefinite DC analysis with Athena Core GMRES. Compare every bias and sweep probe with exact rational MNA. Record numerical breakdown and singularity diagnostics, peak memory, allocations, runtime and the locked provider closure at 100, 1,000 and 10,000 physical elements. [Measurements](modified-nodal-analysis.md)
- [x] Qualify Leto direct LU on the indefinite DC fixtures. All 46,848 probes passed at each tolerance. Record eight false singularities in the published sparse path, replay the correction, and measure dense fallback memory. Use an explicitly selected factor through 256 unknowns. [Pivot and memory evidence](pivoted-direct.md)

<a id="v03"></a>
## 0.3 · AC, impedance and noise

- [x] Stamp typed passive R/C/L branches on arbitrary node pairs using shared boundary elimination. Recover both independent bridge equations with complex drive and reversed endpoints. [API, range checks and assembly measurements](passive-ac-stamps.md)
- [x] Parse flat R/C/L decks with grounded phasor sources and export the assembled sparse equations. Verify both exported rows against an independent complex bridge solution. [Deck qualification](passive-ac-stamps.md#flat-ac-netlists)
- [x] Solve reducible cyclic AC networks and resonant leaf constraints. Check all ring voltages against SciPy and limit dense allocation by remaining core size. [Qualification](ac-direct.md#cyclic-components-and-resonant-leaves)
- [x] Solve large connected passive trees without allocating a dense matrix. Verify every voltage against an independent sparse solver and check physical KCL. [Connected tree qualification](ac-direct.md#connected-trees-above-128-free-nodes)
- [x] Partition the frequency-specific reduced system into independent components and reuse the bounded solver for decks above 128 total free nodes. [Qualification](ac-direct.md#independent-channels)
- [x] Solve a parsed passive AC deck with the bounded Leto backend. Verify solved voltages and KCL against the headless ladder and independent bridge solution. [Solver and qualification](ac-direct.md)

- [x] Specify the Iris visual contract for Bode and PSD data. A 1 kHz cursor reads 1,000 Hz from the headless samples. Reject a current trace bound to a voltage axis; distinguish V²/Hz from V/√Hz and absolute dB references from dimensionless gain. [Typed conversion and cursor qualification](rc-frequency-response.md#spectral-readback-contract)

- [x] At the RC pole recover gain 1/√2 and −45° within 0.1% magnitude and 0.1°. Validate complex values one decade above and below the pole, assessing phase away from zeros. Compare gain and port impedance against independent nodal solutions through the CLI. [RC evidence](rc-frequency-response.md)
- [x] Recover series RLC resonance and Q within 0.5% using the reactance zero and the two half-power points. [Series-branch qualification](capacitor-bank.md)
- [x] Recover one-sided open-circuit resistor noise PSD of 4kTR in V²/Hz within 0.1%. Verify nonuniform-temperature RC ladders against independent nodal power sums and read the pole PSD from the original Iris samples. [Thermal-noise evidence](thermal-noise.md)
- [x] Compare coupled windings with the ideal transformer limit for gain and reflected impedance. Verify finite magnetizing current, secondary polarity, open and short terminations and real-power balance. [Independent winding equations and sweep measurements](coupled-transformers.md)
- [x] Compare ESR/ESL PDN impedance against the driver over a fixed log grid and document temperature, port convention, lossless resonance and supported inputs. [606 CLI comparisons and singular cases](capacitor-bank.md)

<a id="v04"></a>
## 0.4 · Transients and events

- [x] Restart the sampled mixed-signal fixture at the first ideal rectifier drive switch and first ADC transition. At 0.1 s clocks and 10⁻⁷ V/A absolute tolerances, both runs matched the exact LC reference on all 13 edge indices and directions (zero missed or duplicated). All 400 sample pairs replayed bit for bit. Peak errors were 72.1 µV and 69.7 µA. Both runs accepted 3,229 substeps and rejected 1,127 trials with zero failed intervals on the valid waveform. Across 11 Linux x86-64 release test processes, median uninterrupted and restarted fixture times were 239 and 209 µs in that order (includes reference/trace collection); median peak RSS for the combined test was 1,496 KiB. Checkpoint size was 64 bytes. The comparator observes clock boundaries and uses an externally held threshold. [Executable fixture](../crates/electra-circuit/tests/sampled_restart.rs)

- [x] A zero-state RC step reaches 1−e⁻¹ of its final voltage at one time constant within 0.2%. Repeat for RL current. The typed backward Euler models pass at 256 equal steps per time constant and show first-order convergence at 64, 128 and 256 steps.
- [x] Check underdamped RLC period and logarithmic decrement within 0.5%. For a 2 Ω, 0.1 H, 1 mF series branch released from 1 V and zero current, successive positive voltage peaks give 0.00494% period error and 0.01395% logarithmic decrement error at 0.25 ms. Halving the step twice from 1 ms reduced period error about fourfold per refinement. [Executable fixture](../crates/electra-circuit/tests/rlc_ringdown.rs)
- [x] Refine the maximum timestep twice with fixed error controls. At 40, 20 and 10 ms limits, with 10 µV and 10 µA tolerances, the normalized endpoint error fell by factors of 3.99 and 3.97 on a driven 1 H, 1 F lossless branch. Phase readback at the prescribed 0.73 s source change was within 30 µs. A forced rejected trial recovered the exact voltage and current of four manually replayed quarter steps. [Adaptive transient regression](../crates/electra-circuit/tests/adaptive_transient.rs)
- [x] Bound integrated KCL and stored/dissipated energy error to 0.2% of supplied charge/energy. The zero-state 2 Ω, 0.1 H, 1 mF series fixture uses 1,000 steps of 0.1 ms and changes drive from 3 V to 1 V at step 400. Final relative charge and energy errors were 1.01 × 10⁻¹⁵ and 1.02 × 10⁻¹³. Reopening the 64-byte checkpoint before the drive change reproduced every subsequent voltage and current sample bit for bit. [Executable fixture](../crates/electra-circuit/tests/rlc_checkpoint.rs)

<a id="v05"></a>
## 0.5 · Active circuits and model coverage

- [x] Qualify independent uniform resistor tolerances on a 9 V unloaded divider with upper resistance 950–1,050 Ω and lower resistance 1,900–2,100 Ω. The four corners give extrema 342/59 V and 378/61 V. Two 16,384-draw runs at seed 2026 match the six-bin [exact integer reference](../scripts/verify-divider-histogram.py) at thresholds 5.8, 5.9, 6.0, 6.1 and 6.2 V. [Rust regression](../crates/electra-circuit/tests/divider_tolerance.rs)
- [x] Replay an eSim-style digital voltage driver feeding a 1 kΩ, 1 µF RC load. Equal-time updates apply in caller order. Sampling every 1 µs after the 3 V step detects the 1.5 V crossing within 1 µs of the analytical time. On the 9 V divider, the single-node adjoint gives −0.002 and +0.001 V/Ω. Central differences converge fourfold per halving from 16 Ω to 2 Ω. [Executable qualification](../crates/electra-circuit/tests/driver_sensitivity.rs)

- [x] Compare diode I–V, BJT operating point, MOSFET transfer and a biased amplifier’s AC gain against redistributable model decks with pinned parameters, temperature and independent reference output. Require maximum 1% relative error above a documented current floor. The [ideal diode deck](../examples/semiconductor/diode-iv.cir) pins the junction at 27 °C, IS = 1 pA and N = 1.5. Against [ngspice 44.2 output](../examples/semiconductor/diode-iv.dat), the 33-point sweep from −0.1 to +0.7 V gave maximum current error 0.000613% (1 fA denominator floor) and conductance error 0.000647%. Run the deck with ngspice in batch mode to regenerate the voltage, current and conductance columns. The [transistor regression](../crates/electra-circuit/tests/transistor_reference.rs) checks three terminal currents at 65 ideal NPN bias points (1 pA floor), 39 forward-channel level-1 NMOS points (10 pA and 1 pS floors), and −2 V/V common-source gain at three frequencies with a 4 V drain bias. All use committed ngspice 44.2 decks and outputs at 27 °C.
- [x] Simulate zero-energy startup at 0.1 µs steps. Against ngspice 44.2 the [half-wave rectifier](../examples/power/rectifier.cir) gave mean 0.980745 V and peak-to-peak ripple 0.777030 V over 9–10 ms (reference 0.980769 and 0.777095 V). The [ideal synchronous buck](../examples/power/buck.cir) gave 1.999998 and 1.876976 V over 1–2 ms (reference 1.999998 and 1.876973 V). All four errors were below 0.01%, against a 2% limit. The solver distinguishes an exhausted timestep, a zero Jacobian pivot and a Newton iteration limit. [Startup qualification](../crates/electra-circuit/tests/power_startup.rs)
- [x] Qualify an RC-driven Schmitt receiver with 1 V and 2 V thresholds and 100 µs inertial delay. Both output edges agree with analytical RC crossing plus delay within 2 µs. Check short-pulse cancellation and delivery before a simultaneous input reversal. Replay 4,096 seeded samples and check the ±1 Ω divider sweep against its −0.002 V/Ω slope within 0.67 µV. [Executable qualification](../crates/electra-circuit/tests/schmitt.rs)

<a id="v06"></a>
## 0.6 · Schematic to simulation

Workspace 0.6.0 completes all five checks. The [Windows editor replay](https://github.com/ryancinsight/electra/actions/runs/46083748724) repaired both injected faults, replayed undo and redo, reopened the document and matched the exported CLI deck at 1, 2 and 3 V. The final [native qualification](../scripts/verify-native-editor.py) also checks sheet identity, ordered bus lanes and junction incidence after reopen. Electra pins [Metis input history](https://github.com/ryancinsight/metis/pull/608) at `b20399c1` and the [Iris borrowed cursor](https://github.com/ryancinsight/iris/pull/105) at `7f378a65`. Both the plots and cursor consume the original DC columns. [Editor scope and commands](native-editor.md)

- [x] Author and inspect two instances of an EasyEDA Pro-style reusable schematic block. Inject a swapped package pin and missing power pin; assert exact offending IDs. Use Metis pointer/keyboard input to select a hierarchical net and query the corresponding labeled Iris current/voltage traces after save/reopen.

Workspace 0.5.11 qualifies the [two-channel block replay](../integrations/metis-probe/tests/channel.rs) through Metis input handling and labeled Iris readback. The replay uses native virtual-key decoding and local pointer coordinates in-process. The separate provider and native host replay gate remains open.

Workspace 0.5.10 adds Metis pointer capture and keyboard navigation for placed pin rows. The input adapter borrows the visible pin list and uses the pinned Metis core revision bbf6ffc9 with Rust 1.97.

Workspace 0.5.9 streams paired RC probe values from one ladder solve per frequency. The CLI replay checks the paired results against the individual voltage and current paths. Native selection remains open.

Workspace 0.5.8 extends the RC CLI replay to the in-phase RMS current entering the final resistive shunt. Both terminal signs are checked across 17 frequencies using the CLI complex gain and the fixture conductance. Native Metis input replay remains open.

Workspace 0.5.7 validates a reopened schematic voltage probe against all 17 frequency samples emitted by the RC CLI for a loaded two-stage filter. The [CLI replay](../integrations/iris-ac/tests/rc_cli.rs) applies a 2.5 V RMS drive. Native pointer and keyboard selection and solver-derived terminal-current replay remain open.

Workspace 0.5.6 connects reopened schematic pin selections to borrowed Iris voltage and terminal-current series. The [cross-probe fixture](../integrations/iris-ac/tests/probe.rs) checks shared net voltages, opposite terminal currents, duplicate labels and missing columns. Native Metis selection and CLI replay remain open.

Workspace 0.5.3 verifies two placed occurrences against a shared physical pad map. The [package audit fixture](../crates/electra-schematic/tests/package.rs) identifies both swapped pads and the missing supply terminal by occurrence and pin, then verifies the repair.

- [x] Qualify Metis input/undo/selection and Iris axis/cursor extensions in their owning repos. Record provider revisions and a native Electra replay with numerical samples equal to the CLI.

- [x] Create and edit a hierarchical schematic in Metis, wire and label nets, assign pin-aware models, cross-probe and undo. Reopening yields identical canonical connectivity, model bindings and part identities.
Workspace 0.5.15 adds a Windows Metis schematic workbench and compiles placed, pin-aware source and resistor models to the shared DC deck. The platform-independent command replay verifies editing, ERC repair and three CLI-equivalent cursor samples; native execution has a separate Windows replay.

Workspace 0.5.13 adds Metis-selected wiring, net naming and model assignment with host-primary undo/redo. The [editing replay](../integrations/metis-probe/tests/channel.rs) verifies exact restoration, rejected edits, post-reopen part identities and labeled Iris readback. Block authoring in the desktop editor remains open.

Workspace 0.5.12 persists each component model key and its ordered terminal-to-pin map. Repeated placements share immutable definitions in memory, and unbound projects keep their original snapshot encoding.

Workspace 0.5.5 preserves net display labels across reopen and resolves placed pins to distinct net identities even when labels match. Unlabeled snapshots retain the original v1 encoding.

Workspace 0.5.4 adds atomic multi-pin wiring commands with undo and redo. The [reopen fixture](../crates/electra-schematic/tests/rewire.rs) checks byte-identical restoration and rejects stale or missing targets without partial edits.

- [x] Read/write a pinned KiCad schematic and symbol library. Verify untouched supported fields survive, and unknown fields are preserved or a lossy save is blocked with a diagnostic. Verify import using independently generated fixtures.
Workspace 0.5.14 qualifies lossless KiCad 9 property edits. The [independent replay](../scripts/verify-kicad-interchange.py) edits the installed Arduino Nano schematic and regulator symbol library, verifies all bytes outside the value, and reimports both with KiCad CLI 9.0.2.

Workspace 0.5.2 adds versioned native connectivity snapshots that preserve occurrence, pin and net identities and electrical properties. Model bindings, editor state and KiCad interchange remain open.

Workspace 0.5.1 adds occurrence-aware pin connectivity and streaming ERC for required pins and conflicting push-pull drivers. The [rewiring fixture](../crates/electra-schematic/tests/connectivity.rs) verifies exact pin identities and clears both faults after editing.

- [x] On a project containing an unconnected required pin and an output conflict, ERC identifies each. Fix both, simulate through the GUI and CLI, and compare traces at matching sample points.

<a id="v07"></a>
## 0.7 · Board and routing

Workspace 0.7.0 closes all five checks. [kwavers #1177](https://github.com/ryancinsight/kwavers/pull/1177) merged the delegating APIs after 495 local consumer tests and its full CI. The [routed layout replay](../integrations/kicad-board/layout_replay.py) qualifies two translated multi-footprint blocks with explicit net remapping and independent copper identities.

Workspace 0.6.3 qualifies the four-layer board, rule 17 cross-highlighting, ECO and undo, independent KiCad interchange and native fault checks. [Editor commands, scope and evidence](board/editor.md)

Workspace 0.6.1 establishes the shared board crate. The [driver migration inventory](board/driver.md) records the pre- and post-extraction consumer runs.

- [x] Exercise an OrCAD X-style shared constraint ID, EasyEDA Pro layout reuse/ECO with an unrelated locked instance, and DipTrace-style pair tuning. A known length/skew violation and repair must produce the expected signed margin. Verify cross-highlighting survives rename, undo and reload.
Workspace 0.6.2 compares two placement policies on independent KiCad demo boards. All eight runs produced rule violations. The experimental policy stays opt-in. [Protocol, measurements and limitations](board/placement.md)

- [x] Run the research placer against the driver placer on held-out boards under the same router, seeds and time limit. Publish completion, DRC faults, vias, total length, memory and time, including failed routes.

- [x] Place footprints, route two layers and a differential pair on a four-layer design, add vias, keepouts and a copper zone. Verify that a schematic ECO updates the intended pads and reference designators.
- [x] DRC catches an injected short, open, clearance, drill/annular-ring and differential-pair mismatch. Removing each fault clears its diagnostic. Round-trip the board and footprint library and compare connectivity, stack-up, coordinates, drill sizes and zone boundaries.
- [x] Run existing kwavers-driver board consumers through delegating APIs. Preserve routed-pair and UUID contracts, and inventory every extracted module and remaining consumer.

<a id="v08"></a>
## 0.8 · Interconnect and field coupling

[Two-port passivity repair](field/passivity.md) covers the model-fit and termination-energy portion of the via/decap check.

Workspace 0.7.2 adds the [routed rail, native field probe and nominal piezo port](field/ports.md).

Workspace 0.7.1 qualifies the [uniform line and annular field solve](field/interconnect.md).

- [x] Compare peak and spatial temperature rise for two published PCB heater layouts at recorded input power. Use measured locations with uncertainty or an independent simulator under declared stack-up and ambient conditions. Both layouts pass the FiPy comparison at all nine cell centers and the peak. The [infrared observations and simulation limits](field/heater-observations.md) record the remaining physical-validation gap.
- [x] On a pinned board compare fixed-via and joint via/decap candidates under the same component budget against the same target impedance over frequency. Verify the winning trace independently. Detect an injected passivity violation, measure fit change after repair, and check energy into passive terminations. [Coupon, rankings and limits](field/pdn.md) · [Passivity and energy](field/passivity.md)
- [x] Use Metis to probe an Iris rail-drop and thermal overlay at a known board coordinate. Check value, unit, physical position and selected net against solver samples at two zoom levels.

- [x] Recover matched/open/short line reflection coefficients of 0/+1/−1 within 0.01 and the predicted flight time within 1%. Check reciprocity and passivity of a known passive two-port over the declared band.
- [x] Compare extracted per-unit-length C/L on a defined cross section to an analytical reference within 2%; refine twice and require <1% change on the last refinement. Record mesh, conductor and dielectric assumptions.
- [x] Compare temperature-dependent rail drop and dissipated power to an independent circuit/thermal balance within 1%. Validate a 1 MHz nominal piezoelectric equivalent circuit with declared motional R/L/C and clamped capacitance; compare impedance extrema and drive power at the electrical port. Measured-device claims require measured parameters and an independent sweep.

<a id="v09"></a>
## 0.9 · Fabrication and workflow

Workspace 0.9.6 qualifies compact copper contact storage across sparse, overlapping and disconnected layouts. The regressions cover finding order across both index widths and the full supported coordinate, width and clearance ranges. [Measurements](board/editor.md#compact-copper-contact-in-096)

- [x] Reopen a DipTrace-style STEP export in an independent reader. Match connector position, rotation and height to within one declared linear/angular export tick. Inspect board layers, units and orientation through the Metis/Iris 3D preview. The independent reader recovered seven solid groups, all four copper elevations and both keyed connector transforms within 0.001 mm and 0.001°. [STEP and preview results](board/mechanical.md)

- [x] Independently read back copper layers, plated/non-plated holes and outline. Compare pad nets and drill counts exactly and feature positions within one declared export grid unit. Check BOM designators and pick-and-place position, units, rotation and board side. The four-layer export preserved six pads, four plated holes, one nonplated hole, four placements and their BOM designators. Five altered packages were rejected. [Fabrication readback results](board/fabrication.md)
- [x] On each supported desktop OS, open an earlier project, edit a component value, re-simulate, update layout, run DRC, generate the manufacturing package and reopen it. Preserve a recoverable project after an interrupted save. Windows, Ubuntu and macOS each completed the coupled replay. A writer interrupted halfway through staging preserved the original project bytes. [Desktop results](board/desktop-workflow.md)
- [x] Record runtime, peak memory, allocations and return status for the pinned 10k-element linear circuit, nonlinear suite and four-layer board. Establish machine-specific budgets from release-mode runs on named hardware before RC. The three warmed release workloads returned zero on the named Linux holdout. All 60 raw heap profiles matched the reported allocation totals. [Measured capacities](resource-budgets.md)

<a id="v10"></a>
## 1.0 · Stable release

- [x] Record the dated competitor and research evidence through candidate review, including the tested regime and adopt, experiment or defer decisions. The December 3 release review accepts the four dated retrospective records and preserves the original milestone timing gap. Future minor and release-candidate reviews follow the same search policy. [Candidate review and disposition](design-evidence.md#release-candidate-research-review-december-3-2026-us-eastern)
- [x] Audit every physical public API and serialized field for Aequitas dimension and unit, check display/parse round-trips, and trace each graphical surface to Metis and Iris. Re-run provider integration fixtures and list supported competitor workflows and remaining gaps. [Physical interfaces, file units and remaining gaps](physical-interfaces.md)

- [x] At beta publish the supported component/model levels, analyses, SPICE syntax and KiCad format versions; list unsupported fields and diagnostics. Freeze file migration rules and versioned API contracts. Explicitly specify the validated bandwidth/material regime for board field extraction. [Beta support matrix and compatibility baseline](design-evidence.md#public-api-and-file-compatibility-baseline)
- [x] At RC run three clean-install workflows: discrete amplifier, switching supply and a piezoelectric driver/load board. Archive project inputs, model provenance, reference traces, simulated node currents and power, DRC and manufacturing readback. Reproduce each on macOS, Windows and Linux. All nine archives passed from the same reviewed tree. [Three-host replay and artifacts](https://github.com/ryancinsight/electra/actions/runs/46223535967)
- [x] Qualify the exact RC against accepted numerical and performance budgets, validate both released Atlas consumers, verify artifacts against the reviewed source tree and dependency closure, and close correctness and compatibility blockers before tagging 1.0. The published Electra 0.9.9 candidate passed the numerical replay and Linux and Windows capacity budgets. Both released consumers passed from their locked registry artifacts. The six rebuilt archives matched their published digests and reviewed dependency graph. The separate strict provider audit stays open and blocks stable promotion. [Exact Electra 0.9.9 receipts](resource-budgets.md#qualification-from-the-099-source)

### Sprint acceptance to v1.0.0

The [ordered sprint backlog](../backlog.md#versioned-sprints-to-v100) assigns crate ownership and prerequisites. Record a full source SHA, resolved dependency locks, fixture/toolchain versions, test or workflow receipts and any package identities for each exit. The numbered release checks above carry the project-wide progress count. The nested checks below track the evidence needed to promote each sprint.

- **v0.9.5 · Exact board geometry** [PR #112](https://github.com/ryancinsight/electra/pull/112)
  - [ ] Verify the landed geometry revision against the independent exact oracle and regression cases for concave crossings, edge and vertex contact, zero-length segments and coordinate limits. Confirm the check allocates nothing and document its centerline and single-polygon semantics.
  - [ ] Confirm the registered pre-push and hosted results apply to the landed tree. Verify version agreement for the six packages, root lock and four standalone locks. Reproduce the six archives and verify registry identities before using the published patch for production consumer locks.

- **v0.9.6 · Aequitas dimension closure**
  - [ ] Record published Aequitas provider and lockfile identities. Verify exact, signed and fractional root behavior, rejection of inexact roots, dimension and unit equivalence, type-level mismatch diagnostics and the affected consumer type contracts.
  - [ ] Re-run typed network, circuit and field cases with defaults disabled where applicable. Show that `typenum` is absent from the locked Electra workspace and that the default dependency audit reports only reviewed remaining packages.

- **v0.9.7 · Eunomia closure and strict audit**
  - [ ] Record published Eunomia and derive provider identities. Qualify no-default-feature scalar and complex behavior used by Electra, including square roots and polar form. Verify ABI/layout and serialized byte fixtures where promised, and record the compatibility outcome for public bytemuck traits in the provider.
  - [ ] Update the root and standalone integration locks. Run `python3 scripts/check-dependencies.py` and `python3 scripts/check-dependencies.py --strict-transitive` with the committed workspace lock. Require zero external direct dependencies and zero inherited third-party package versions for the release workspace. Run the adapter-specific audit and locked provider integration replays. Close the [v0.1 provider check](#v01) with receipts.

- **v0.9.8 · Consumer release rehearsal**
  - [ ] In CFDrs, select a release artifact that executes the linked `cfd-1d` hydraulic path. Record the release source and lock, install it from its distribution channel and exercise the hydraulic stamp, constraints and conservation through the shipping entry point.
  - [ ] Resolve the [Kwavers Driver 0.5.1 release SemVer failure](https://github.com/ryancinsight/kwavers/actions/runs/46678196744) through a compatible API correction or the correct consumer version increment. Install the release-shaped driver artifact and replay IR drop, routed-pair/UUID behavior and the affected board geometry with the published Electra patch dependency.
  - [ ] Record the two resolved downstream locks, exact test results and released-artifact upgrade path for the RC. Advance Atlas to the published provider and the qualified consumer commits together. Verify the exact-tree pin waiver was retired at the coordinated cutover, and record the Atlas verification receipt. [Existing alignment and release gaps](../integrations/README.md#source-pinned-consumers) · [Waiver](https://github.com/ryancinsight/atlas/pull/873)

- **v0.9.9 · Compatibility and evidence freeze**
  - [ ] Document which historical research records can be recovered. Keep retrospective entries dated as retrospective and record the maintainer decision on the four missing contemporaneous reviews before closing the research gate. Refresh the register with dated method, source maturity, tested regime and adopt/experiment/defer decisions. [Existing research evidence](design-evidence.md#keeping-the-evidence-current)
  - [ ] Run frozen-beta SemVer/API checks for all six crates and replay documented MSRV, CLI output/diagnostics, netlist, snapshot and file migration contracts. Verify native selection, typed Iris readback, project save/recovery and KiCad/manufacturing round-trip within the published support matrix.
  - [ ] Resolve all four standalone locks and exercise the release packaging workflow with prerelease-compatible sibling requirements. Establish dependency publication order from the manifests and verify a clean registry install against retained archives. Freeze the support matrix and record the candidate revision and the named host workloads/budgets.

- **v1.0.0-rc.1 and replacement RCs · Exact candidate qualification**
  - [ ] Resolve the released CFDrs and Kwavers Driver candidates from their public distribution channels. Require artifact/release IDs, consumer source commits, committed locks or build provenance, and explicit selection of the same published Electra RC version, source and applicable archive checksums. Replay the hydraulic and board/IR-drop workflows from clean installs.
  - [ ] From the exact RC run all six crate gates, strict audit, frozen-beta API and format compatibility, the three board workflows on Windows/macOS/Linux and the pinned numerical and allocation/runtime/memory budgets. Archive all nine desktop replays, independent readback, tool versions, limits and observed results. Record any superseded candidate by SHA and repeat release qualification after source or dependency changes.
  - [ ] Use explicit prerelease requirements in the consumer release manifests and verify the resolved lock selects the intended RC. Rebuild and compare all six RC archives from the reviewed source, validate their registry and sibling checksums, and record the dated RC research refresh. Close the top-level RC gate only after both released-consumer checks and all technical evidence pass.

- **v1.0.0 · Stable release**
  - [ ] Verify that the RC-to-stable diff is limited to reviewed release metadata and expected lock/version changes, or qualify a new RC for any behavior, dependency-source or compatibility change. Rebuild, compare and clean-install the stable cohort at the exact stable revision. Publish in dependency order and verify all registry archive receipts and the stable install.
  - [ ] Tag the reviewed stable revision after the inherited v1 gates pass. Record the release notes, API/file support, six archive checksums, the production Atlas pins and the consumer upgrade from the accepted RC to the stable provider.
