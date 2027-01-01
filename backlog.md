# Electra backlog

[Atlas v1 dependency backlog and release checklist](docs/atlas-v1-handoffs.md)


**Workspace version 0.12.2** · [Release cohort](docs/release-cohort.md) · [Audit evidence](gap_audit.md)

- [minor] Verified native PSP103 against PSP103_VA 103.6.0 and asymmetric reciprocal fixture extraction in published Circuit 0.19.0 and AC 0.15.0. Preserve the [registry receipts](https://github.com/ryancinsight/electra/issues/518#issuecomment-8279524645) and regression cases from #514 and #515.
- [patch] The inherited inventory audit now checks ownership and checksums. Retain [#519](https://github.com/ryancinsight/electra/issues/519) for removal of both provider dependencies before stable promotion.
- [minor] Extend the validated PSP domain beyond the uniform long-channel card under [#433](https://github.com/ryancinsight/electra/issues/433). Preserve the four live circuit replays.
- [patch] Preserve the Verilog-A frontend progress and expression checks (#524, #525). Preserve the [VM and solver regressions](docs/verilog-a-evaluation.md#6-voltage-only-execution) across the 16-node boundary (#526, #549–551).
- [patch] Give parameter defaults and runtime expressions the same integer-division semantics (#557) and audit remaining #556 findings.
- [major] Resolve plugin label ownership (#553) and coordinate first VA publication with [#538](https://github.com/ryancinsight/electra/issues/538).
- [patch] Preserve the [prior release and Kwavers Driver 0.9.0 adoption evidence](https://github.com/ryancinsight/electra/issues/443).

### Historical milestones

The December 3 candidate review records the disposition of the earlier research windows. Both released consumers passed the clean registry replay against 0.9.9. The published 0.9.9 candidate passed its numerical, registry, consumer and platform capacity replays. The strict provider dependency audit remains open. [Release checklist](docs/checklist.md)

Electra Review 0.1.0 is a new crate and command that reviews a KiCad schematic. Fourteen rules cover ratings, bus pull-ups, missing capacitors and clamps, the consolidation of parts, and power circuits that lose more than a modern one. Each finding states its facts, where they come from, and when the design is right as it is. For the power circuits it solves the present and the other circuit with `transient::power::Converter`, which is new in Electra Circuit and gives the losses of a step-down or step-up converter in its steady state. The published Review baseline is now 0.2.0. [Design review](docs/design-review.md)

Electra Circuit gains `transient::Pattern`, which finds the durations of a switching pattern for conditions on the state, such as arrival at zero voltage with zero current, from a given or a periodic start. It returns the exact slopes for a controller. Released in 0.15.0. [Switching times](docs/switched-linear.md#switching-times)

Next release after Electra Circuit 0.17.0 (breaking: the onsets and stops of a campaign take `transient::Instant`, and noise densities have their quantities as types):

- Circuit: `NoisePoint` holds aequitas densities, and `InputNoise` tells the noise in series with a voltage source from that beside a current source. `noise_sweep_with` takes `AddedNoise`: flicker noise and `NoiseGenerator`s for the voltage and current noise that a data sheet states for an amplifier. It replaces `noise_sweep_with_flicker`.
- Circuit: `periodic` and `timed` tell a charge that every period keeps from a drift by the rounding of all intervals, and extrapolate from the laps so far where a diode conducts less and less. Circuits with many states and pieces, such as nodes between open transistors, no longer fail or take minutes. Breaking: the onsets of a `Fault`, `Fault::Stop` and `Campaign::stops` take a `transient::Instant`. New: `SwitchedCircuit::state` builds a start from typed voltages and currents.

Next release of Electra Circuit (0.16.0) and Electra Review:

- Circuit: `Run::timed` finds the durations of a gate pattern that bring a circuit from a netlist to wanted voltages and currents in its periodic state, through every diode, current limit and curved part. [Switching times of a circuit](docs/switched-linear.md#switching-times-of-a-circuit) Breaking: `CircuitError` has the new variants `Aims` and `Times`.
- Circuit and review: faults of the load and of a gate driver in a campaign (`Fault::Bridged`, `Broken`, `Dropped`), the charge through each part, open findings for kinds of faults that no run contains, and `review_supply_range`, which asks for a campaign at both ends of a supply range. [Switching review guide](docs/switching-review.md) Breaking: `Stress` has a new field and is `#[non_exhaustive]`; `Campaign::run` refuses a stuck or shorted switch that starts after the end of the run, and a stuck switch of another netlist.

Electra Circuit 0.15.0, AC 0.12.4, Network 0.12.1, Board 0.10.0, Board Field 0.13.0 and Schematic 0.9.22 add detail to the models and release the reviews of all crates.

- Circuit: capacitors that depend on their voltage and inductors that saturate in the exact switched-circuit solver, also as the output capacitance of a power transistor; diode, Gummel–Poon, level 1 and power MOSFET models with charges, breakdown and reverse recovery; Newton's method for DC bias and transfer curves with these devices; Monte Carlo, corner, extreme and sensitivity analysis; burst responses and switching times; capacitors, inductors, `SIN`, `PULSE` and `PWL` sources and `.tran` in decks; response to small signals and transients with devices and their charges. All transients limit their error per step. The periodic search finds circuits whose states hold only rounding, and refuses currents that grow for ever. Resonant circuits run in half the instructions and a fifth of the allocations. Breaking: Athena Core 0.8 is part of `MnaError`. [Switched networks](docs/switched-linear.md) · [Devices](docs/semiconductor-models.md) · [Nonlinear circuits](docs/nonlinear-dc.md) · [Linear transients](docs/linear-transient.md) · [Tolerances](docs/circuit-tolerance.md)
- AC: skin and proximity effect of wires, tubes, foil and litz, causal dielectric loss, lossy coaxial cable, core loss, inductor and transformer with parasitics; an exact bimorph solver and the bimorph as sensor and circuit element. [Conductors](docs/conductor-loss.md) · [Windings](docs/winding-loss.md)
- Network: conjugate gradients solve long rails and planes that used to fail, and `solution` keeps the digits that one number cannot hold.
- Board and Board Field: track resistance and inductance from DC to the skin limit, thick microstrip and stripline, vias with their skin effect. Breaking: board distances are Aequitas lengths, copper is a `Metal`, and placed capacitors have their own branch type. [Tracks](docs/field/trace.md)
- Schematic: sheets are indexed, so lookups in large projects no longer scan them.

Electra AC 0.12.3 publishes the uniform line without cancellation (#203) and the move to Eunomia 0.13.15, which had landed after 0.12.2 was released.

Electra Circuit 0.14.1 stores the sparse direct factor in a few flat arrays, which lowers its peak heap by 10 to 50 % and shortens long sweeps, with bit-identical results. [Measurements](docs/sparse-direct.md#cost)

Electra Circuit 0.14.0 and AC 0.12.2 speed up switched circuits and the bimorph solver. A run keeps the phases and state maps it has prepared, `Interval::phase` is a shared `Arc<Phase>`, `Run` is no longer `Copy`, and `Run::restart` and `Phase::state` are new. The event search leaps past settled parts, which removes most `ModeError::Interval` refusals in stiff circuits and a delay of slow crossings beside a fast node. Two failures stay open: two zero-drop diodes at rest can end in `CircuitError::Events`, and `periodic` does not converge from every start. [Switched networks](docs/switched-linear.md)

Electra Board 0.9.21 and Schematic 0.9.21, with Circuit 0.14.0, remove quadratic work and copies without a change of their API. Fabrication records, copper contacts and block placement are looked up by position or name instead of by full scans, and deck names live in one buffer. [Board checks](docs/board/editor.md)

Electra AC 0.12.1 adds `piezo::Plate`: the exact loaded impedance of a thickness-mode plate or pillar and its Butterworth–Van Dyke modes from size and material. Electra Circuit 0.13.2 uses it to model the Open-LIFU transmit module from its published schematic. [Example and limits](docs/openwater-transmit.md)

Electra Circuit 0.13.1 adds `transient::circuit`, which builds exact switched circuits from typed parts and follows diode, current-limit and level events. It covers the linear and piecewise-linear part of issue #173; companion models for nonlinear devices and the deck syntax stay open. [Switched networks](docs/switched-linear.md)

The 0.12.0 minor moves the provider cohort to Aequitas 0.14.0 and Eunomia 0.13.14. Electra Network, AC and Board Field move to 0.12.0 and Electra Circuit to 0.13.0, because Aequitas quantities are part of their public APIs. Electra Board and Electra Schematic have no provider dependency and stay at 0.9.20. Aequitas 0.13 limits unary negation to quantities that add, so the generic network solvers now state `Neg` as a bound. The piezo beam now types its rigidity as `BeamFlexuralRigidity` (N·m²; it was `FlexuralRigidity`, N·m), its moduli as `ElasticModulus` and its moment coefficient as `PiezoMomentCoefficient`, and `Bimorph::new` takes a `BimorphSpec` with named fields (issue #189). The lock keeps its three inherited third-party package versions. Athena Core stays at 0.5.0: 0.7.0 requires Aequitas ^0.12.0, which would put two Aequitas minors in the lock.

The 0.11.0 minor moves the provider cohort from Aequitas 0.11.0 to Aequitas 0.12.0. Electra Network, AC, Board Field and Circuit take minor bumps (`0.11.0`, `0.11.0`, `0.11.0` and `0.12.0` respectively) because Aequitas quantities are part of their public APIs or dependency graph. Electra Board and Electra Schematic have no Atlas provider dependency and stay at `0.9.20`. `athena-core` stays at `0.5.0` (which has no Aequitas dependency); upgrading to `athena-core 0.6.x` waits until Athena releases against Aequitas 0.12.0. No Electra source or test changes were required.

The 0.10.0 minor moves the provider cohort to Aequitas 0.11.0 and Eunomia 0.13.0. Electra Network, AC, Circuit and Board Field expose Aequitas quantities and Eunomia `Complex64` in their public APIs, so the breaking provider minors advance those four crates to 0.10.0. Electra Board and Electra Schematic have no provider dependency and stay at 0.9.20. No Electra source or test changed: Electra uses no integer-element complex numbers, no Eunomia `I8`, `I16` or `I32` elements, custom `AbsoluteTolerance` epsilons, or `f32` conversions through scaled units (its `f32` fixture uses base SI units), and every workspace and integration test passes unchanged. Athena Core 0.4.0 still requires Eunomia ^0.12.1, so the lock carries both Eunomia minors until Athena moves to 0.13. [Release checklist](docs/checklist.md#v01)

Electra Circuit 0.11.0 moves to Athena Core 0.5.0, which runs on Eunomia 0.13, so the lock now carries one Eunomia minor. `MnaError::Krylov` exposes Athena's `Termination`, so Electra Circuit takes a minor while the other crates, which don't depend on Athena, stay where they are.

The 0.9.20 patch sizes the reusable Athena GMRES basis to the iteration budget. For a 50,000-element fixture and a one-step budget, peak heap during sweep preparation falls by 9,603,000 bytes. [Krylov workspace measurements](docs/resource-budgets.md#budget-sized-mna-krylov-bases-in-0920)

The 0.9.19 patch shares indexed CSR cursors across DC topology and MNA rank assembly. The 150,000-element fixture uses 480,008 fewer peak heap bytes during isolated rank verification. [Row-offset measurements](docs/resource-budgets.md#compact-mna-assembly-offsets-in-0919)

The 0.9.18 patch shares the compact indexed entry with saved MNA pivot metadata when the worst-case fill-in count fits. The 50,000-element fixture uses 160,000 fewer peak heap bytes during isolated rank verification. [Pivot measurements](docs/resource-budgets.md#compact-mna-pivot-ends-in-0918)

The 0.9.17 patch shares 12-byte indexed coefficients across DC adjacency and compact MNA rank assembly. The 50,000-element controlled circuit uses 320,000 fewer peak heap bytes during isolated rank verification. [Rank measurements](docs/resource-budgets.md#compact-mna-rank-coefficients-in-0917)

The 0.9.16 patch shares the CSR row cursor across 32-bit and machine-word offsets. The compact 200,000-node chain requests 800,004 fewer heap bytes during preparation. [CSR measurements](docs/resource-budgets.md#compact-csr-row-cursors-in-0916)

The 0.9.15 patch reuses independent DC right-hand-side storage for the conservation scan. The 200,000-node fixed hub retains 1,600,000 fewer heap bytes. [Workspace measurements](docs/resource-budgets.md#reused-dc-workspace-in-0915)

The 0.9.14 patch reuses the physical result when independent DC rows would repeat a sweep. It preserves the sweep budget and the caller's ordered checks. The final conservation scan records reactions and residuals in one pass. [Sweep measurements](docs/resource-budgets.md#stationary-dc-sweeps-in-0914)

The 0.9.13 patch prepares independent DC networks without CSR offsets or an anchoring traversal. The 200,000-node fixed-hub fixture requested 1,800,008 fewer heap bytes during preparation. [Preparation measurements](docs/resource-budgets.md#independent-network-preparation-in-0913)

The 0.9.12 patch stores independent DC rows without a neighbour count and specializes the shared sweep for an empty neighbour iterator. The 200,000-node fixed-hub fixture used 727,272 fewer peak heap bytes than 0.9.11. [Independent-row measurements](docs/resource-budgets.md#packed-independent-rows-in-0912)

The 0.9.11 patch makes prescribed-boundary indices use the compiled topology's width. Preparation of the 200,000-node fixed-hub network retained 727,272 fewer heap bytes. [Boundary measurements](docs/resource-budgets.md#compact-prescribed-boundary-entries-in-0911)

The 0.9.10 patch uses the existing compact CSR index for the anchoring traversal stack. It requests 2,097,136 fewer bytes while preparing a 200,000-node network with a free hub. [Network preparation measurements](docs/resource-budgets.md#compact-anchoring-stack-in-0910)

The 0.9.9 patch reduces MNA rank-check peak heap by 2.5–2.7% with compact pivot owners. It verifies the registry checksums and reviewed source of the Electra packages resolved by each released consumer. The earlier Linux setup now installs only the KiCad packages used by the desktop replay, reducing mirror traffic for the acceptance runs. [Rank measurements](docs/resource-budgets.md#compact-pivot-ownership-in-099) · [Consumer replay](integrations/README.md#checking-a-released-consumer)

The 0.9.8 patch shares the in-place CSR row cursor between network assembly and MNA rank checks. It stores one offset per saved pivot row. Isolated rank preparation used 4.8–5.1% less peak heap and one fewer allocation. [Rank and sweep measurements](docs/resource-budgets.md#rank-assembly-storage-in-098)

The 0.9.7 patch shares branch-ordered CSR assembly, anchor checking and relaxation across compact and machine-word network layouts. Peak prepared-solver heap fell by 11.7–18.5% on three 40,000-node fixtures. [Network qualification](docs/resource-budgets.md#compact-network-topology-in-097)

The 0.9.6 patch specializes the native copper sweep and connectivity forest for compact conductor indices and narrows overlap comparisons to 64-bit arithmetic. It preserves ordered findings and cuts peak checker heap by 34.7–37.1% across four layouts. [Copper qualification](docs/board/editor.md#compact-copper-contact-in-096)

The 0.9.5 patch shares a borrowed edge traversal for strict polygon containment and boundary distance. The copper contact sweep reuses sorted index storage and rejects vertically separated candidates before computing distance. [Polygon regressions](crates/electra-board/tests/polygon.rs) · [Copper sweep measurements](docs/board/editor.md#sparse-copper-timing-and-peak-memory)

The 0.9.4 patch corrects cancellation in reduced DC voltage sweeps. It preserves the order of current contributions and reuses invariant work across samples. [Numerical and performance evidence](docs/resource-budgets.md#coupled-voltage-sweeps-in-094)

The 0.9.2 patch reduces the memory held by prepared DC networks, preserves the ordered solve and its diagnostics, and checks local workspace package versions across the standalone integration locks during release verification. [Measured solver changes](docs/resource-budgets.md#prepared-dc-network-storage-in-092)

The release sequence below defines the v1 product scope. Each item has a dependency, deliverable and acceptance fixture. Implementation evidence lives in the [release checklist](docs/checklist.md). Versions are targets. Each verified development increment between minor milestones advances the workspace patch version. Completing the next minor milestone advances the minor version and resets the patch to zero. The 0.2.0 source recorded general DC, 0.3.0 recorded AC qualification, and the 0.4.0 workspace records transient fixture qualification. Workspace 0.4.1 records the first 0.5 increment, [independent divider tolerance analysis](https://github.com/ryancinsight/electra/pull/22). Workspace 0.4.2 adds ordered RC drive updates and divider adjoint sensitivity. Workspace 0.4.3 adds sampled Schmitt hysteresis with inertial delay and a single pending edge. Workspace 0.4.4 adds the fixed-temperature ideal junction current and differential conductance API. Workspace 0.4.5 qualifies ideal NPN, forward-channel square-law NMOS and a resistively loaded common-source amplifier against ngspice. These are static branch APIs; nonlinear deck solving remains open. Workspace 0.5.0 completes the scoped 0.5 checklist with nonlinear half-wave rectifier and ideal synchronous buck startup verification. Workspace 0.5.1 adds occurrence-aware pin connectivity and streaming ERC for required pins and conflicting push-pull drivers. The [rewiring fixture](crates/electra-schematic/tests/connectivity.rs) verifies exact pin identities and clears both faults after editing. Workspace 0.5.2 adds versioned native connectivity snapshots that preserve occurrence, pin and net identities and electrical properties. Model bindings, editor state and KiCad interchange remain open. Workspace 0.5.3 verifies two placed occurrences against a shared physical pad map. The [package audit fixture](crates/electra-schematic/tests/package.rs) identifies both swapped pads and the missing supply terminal by occurrence and pin, then verifies the repair. Workspace 0.5.4 adds atomic multi-pin wiring commands with undo and redo. The [reopen fixture](crates/electra-schematic/tests/rewire.rs) checks byte-identical restoration and rejects stale or missing targets without partial edits. Workspace 0.5.5 preserves net display labels across reopen and resolves placed pins to distinct net identities even when labels match. Unlabeled snapshots retain the original v1 encoding. Workspace 0.5.6 connects reopened schematic pin selections to borrowed Iris voltage and terminal-current series. The [cross-probe fixture](integrations/iris-ac/tests/probe.rs) checks shared net voltages, opposite terminal currents, duplicate labels and missing columns. Native Metis selection and CLI replay remain open. Workspace 0.5.7 validates a reopened schematic voltage probe against all 17 frequency samples emitted by the RC CLI for a loaded two-stage filter. The [CLI replay](integrations/iris-ac/tests/rc_cli.rs) applies a 2.5 V RMS drive. Native pointer and keyboard selection and solver-derived terminal-current replay remain open. Workspace 0.5.8 extends the RC CLI replay to the in-phase RMS current entering the final resistive shunt. Both terminal signs are checked across 17 frequencies using the CLI complex gain and the fixture conductance. Native Metis input replay remains open. Workspace 0.5.9 streams paired RC probe values from one ladder solve per frequency. The CLI replay checks the paired results against the individual voltage and current paths. Native selection remains open. Workspace 0.5.10 adds Metis pointer capture and keyboard navigation for placed pin rows. The input adapter borrows the visible pin list and uses the pinned Metis core revision bbf6ffc9 with Rust 1.97. Workspace 0.5.11 qualifies reusable channel placement, targeted package-fault inspection and post-reopen selection of distinct labeled voltage and current traces. [Replay instructions](docs/schematic-channel-replay.md). Workspace 0.5.12 persists each component model key and its ordered terminal-to-pin map. Repeated placements share immutable definitions in memory, and unbound projects keep their original snapshot encoding. Workspace 0.5.13 adds Metis-selected wiring, net naming and model assignment with host-primary undo/redo. The [editing replay](integrations/metis-probe/tests/channel.rs) verifies exact restoration, rejected edits, post-reopen part identities and labeled Iris readback. Block authoring in the desktop editor remains open. Workspace 0.5.14 qualifies lossless KiCad 9 property edits. The [independent replay](scripts/verify-kicad-interchange.py) edits the installed Arduino Nano schematic and regulator symbol library, verifies all bytes outside the value, and reimports both with KiCad CLI 9.0.2. Workspace 0.5.15 adds a Windows Metis schematic workbench and compiles placed, pin-aware source and resistor models to the shared DC deck. The platform-independent command replay verifies editing, ERC repair and three CLI-equivalent cursor samples; native execution has a separate Windows replay. Package publication and consumer adoption are tracked by their release gates. The [design evidence](docs/design-evidence.md) records official product sources, recent papers, limitations and acceptance fixtures. Each minor release refreshes this register. All GUI work goes through Metis and all visualization through Iris. Extend reusable capabilities in the owning provider. Physical values use Aequitas across storage, simulation, display and export.

## Versioned sprints to v1.0.0

The release line is shared by all six Cargo crates. In `vX.Y.Z`, `X` is the public compatibility generation, `Y` is the qualified product milestone, and `Z` is the verified patch increment within that minor. `v0.1.0` through `v0.9.0` establish the historical milestones below. The numbered patch increments in this backlog record the intervening slices. From `v0.9.4`, advance one patch sprint at a time. Record source version bumps, registry publications, consumer adoption and GitHub tags independently. Earlier workspace increments retain their historical release status, including versions that were never separately published. `v1.0.0-rc.N` uses the final major/minor/patch tuple and increments the prerelease ordinal for each changed candidate.

### Starting point

Reviewed December 2, 2026. The v0.9.1 increment established the relaxation profile and aligned the standalone locks. The v0.9.2 increment compacted prepared network storage and added release checks for the standalone locks. The v0.9.3 adoption record qualified the first landed consumer switches on the v0.9.2 provider. The v0.9.4 increment corrected compensated voltage sweeps and aligned the published provider with both consumer defaults.

The v0.9.4 registered source has six verified registry archives and both default-branch consumer locks aligned in Atlas. The v0.9.4 numerical, capacity and three-platform receipts qualify their recorded source. The released CFDrs Python artifact predates the Electra edge, and the published Kwavers driver lacks it. Source-pinned CI and archive installs already recorded remain valid for that baseline. [Provider and consumer receipts](integrations/README.md#source-pinned-consumers) · [v0.9.4 replay](docs/resource-budgets.md#candidate-replay-from-the-094-source)

Four standalone Rust integration locks track the workspace version in addition to the root lock. The KiCad board replay is a separate fixture. The package and adapter gates cover all six crates even though plain `cargo test` defaults to the network and circuit members. [Package workflow](.github/workflows/workspace-packages.yml)

### Ordered release work

| Sprint | Depends on | Deliverable and release boundary |
| --- | --- | --- |
| v0.9.5 | v0.9.4 | Finish [PR #112](https://github.com/ryancinsight/electra/pull/112). Qualify exact, strict containment of an entire trace centerline in one drawn polygon, including concavity, outline contact and integer limits. Rebuild all six packages and review the affected driver behavior with the resolved lock. Track publication and coordinated Atlas adoption as separate receipts. Advance Atlas only with a published provider and both qualified consumer locks. |
| v0.9.6 | v0.9.5 | Qualify Aequitas dimension arithmetic and exact roots in the owning provider. Establish the published Electra-compatible provider and demonstrate the disappearance of `typenum` from the resolved Electra graph with typed probes, dimension-law and downstream compatibility evidence. |
| v0.9.7 | v0.9.6 | Qualify the Eunomia scalar, complex math and packed-layout closure in the owning provider. Verify documented representation and byte-layout contracts and the remaining third-party edges in published provider versions. Update the Electra locks and satisfy the existing zero-inherited-dependency gate. [Provider contract inventory](docs/architecture.md#atlas-only-dependency-rule) |
| v0.9.8 | v0.9.7 | Rehearse consumer releases and the Atlas cutover. Qualify the published patch provider with default-branch consumer locks, verify a CFDrs release path for the actual hydraulic kernel and resolve the Kwavers Driver SemVer failure. Reproduce both installed consumer workflows on release-shaped artifacts. Record the candidate upgrade path and the coordinated Atlas pin cutover, including retirement of the bounded waiver. [Atlas #873](https://github.com/ryancinsight/atlas/pull/873) |
| v0.9.9 | v0.9.8 | Close the research evidence decision and refresh the dated register. Compare all six public APIs and the documented project/netlist/CLI contracts to the frozen beta baseline. Rehearse package publication, clean installs, exact consumer dependency selection and migration/recovery. Freeze the candidate feature and compatibility surface. [Beta baseline](docs/design-evidence.md#public-api-and-file-compatibility-baseline) |
| v1.0.0-rc.1 | v0.9.9 | Produce a registry-resolvable candidate cohort. Qualify the exact revision on all three desktop hosts, replay the existing numerical and resource budgets, and install both released consumer artifacts with provenance for that exact RC. Record all package and consumer receipts. |
| v1.0.0-rc.N | Prior RC requiring a fix | Advance the RC ordinal for each replacement candidate. Repeat source, package and both consumer identity checks for the new SHA and rerun every applicable gate. |
| v1.0.0 | Accepted RC and all [release gates](docs/checklist.md#v10) | Review the diff from the accepted RC, qualify the exact stable tree and build/package/install all six stable crates. Publish verified archives in dependency order, verify registry checksums and installation, then record the stable tag, release notes and Atlas/provider link receipts. |

Provider and consumer work can proceed while its Electra sprint is queued. Promote only after the preceding sprint's exit criteria pass. If an additional 0.9 patch is needed, assign the next unused patch number in sequence and update both tables. A blocked sprint keeps its gate open and records the blocking provider, consumer or evidence decision.

### Crate responsibilities and v1 gates

| Crate | Work before v1 | Evidence owned by the crate |
| --- | --- | --- |
| `electra-network` | v0.9.6 typed provider compatibility, v0.9.7 locked closure, v0.9.8 both consumer replays | Fixed/free and reversed branch stamps, signed hydraulic/electrical conservation, prepared topology order, bounded storage and the legacy driver IR-drop bit pattern. [Network tests](crates/electra-network/tests) |
| `electra-circuit` | v0.9.6 quantity compatibility, v0.9.9 API/CLI freeze, RC numerical and install replay | Exact rational DC/MNA and coupled sweeps, fatal solver diagnostics, transient rejection/restart, pinned active-device and startup references, and the installed `electra` divider. [Circuit tests](crates/electra-circuit/tests) |
| `electra-ac` | v0.9.7 complex/scalar provider replay, v0.9.9 supported deck and Iris units freeze | Physical KCL, grounded passive decks and documented bounded solver paths, transformer, RC noise, PDN, line/passivity and typed Bode/PSD readback. [AC tests](crates/electra-ac/tests) · [Iris integration](integrations/iris-ac) |
| `electra-schematic` | v0.9.9 snapshot, KiCad and Metis/Iris migration replay | Stable occurrence/pin/net IDs, hierarchical binding, atomic undo/redo, ERC repair, byte preservation or explicit rejection on interchange, and native/CLI cursor equality. [Schematic tests](crates/electra-schematic/tests) · [Metis integration](integrations/metis-probe) |
| `electra-board` | v0.9.5 geometry, v0.9.8 driver adoption, v0.9.9 PCB and fabrication compatibility | Strict polygon oracle, routed-pair/UUID compatibility, four-layer fault injection, KiCad and independent manufacturing readback, STEP and native preview. [Board tests](crates/electra-board/tests) · [Board replay](integrations/kicad-board) |
| `electra-board-field` | v0.9.6 physical typing, v0.9.7 scalar-provider replay, RC coupled qualification | Typed rail, thermal, PDN and piezoelectric port results against the existing references and documented validity ranges. [Field tests](crates/electra-board-field/tests) · [Field qualification](docs/checklist.md#v08) |

### Scope held at the beta boundary

Ship the documented [support matrix](docs/design-evidence.md#public-api-and-file-compatibility-baseline). Keep wider general sparse AC and floating AC sources, arbitrary nonlinear SPICE decks, general tolerance and adjoint sweeps, unrestricted autorouting, physical plane-fill/clearance inference from polygon coverage, and broader field or measured-device claims in follow-up scope. A defect inside the frozen support matrix blocks promotion. Use Aequitas for physical typing, Athena/Leto for their qualified solver paths, Metis for interaction and Iris for display. Track provider fixes in the owning repositories.

<a id="electra-01"></a>
## ELECTRA-01 — 0.1 Resistive DC and shared network math [minor] — todo

- priority: architecture
- needs: none
- Deliverable: Ship the headless resistor-network API and CLI. Extract CFDrs’ boundary-eliminating stamp and kwavers-driver’s ordered relaxation sweep. Preserve public driver behavior and CFD unit boundaries. Register the repo and verify first-party dependency provenance.
- Exit: Packaged divider and PCB rail, a hydraulic network, floating-island rejection, exact consumer revision replay.
- Carry Aequitas types through both shared kernels, both consumers, diagnostics and tolerances. Keep the upstream third-party closure visible and reduce it in the providers.
- [Acceptance checklist](docs/checklist.md#v01)

<a id="electra-02"></a>
## ELECTRA-02 — 0.2 Modified nodal analysis and a real netlist model [minor] — done (qualified scope)

- priority: correctness
- needs: 0.1
- Deliverable: Introduce node and branch unknowns, independent floating voltage sources, the four controlled-source families, DC sweeps and reusable symbolic topology. Add hierarchical subcircuits, model/parameter scoping, common numeric suffixes and source-line diagnostics. Carry the existing Aequitas types into voltage/current unknowns and model parameters. Qualify the Leto/Athena closure and indefinite solve path.
- Exit: Reversing a floating source reverses its measured polarity. Rank deficiency and incompatible ideal sources have distinct diagnostics. Voltage and current gains match analytical controlled-source cases.
- Implemented the streaming, single-source DC transfer analysis for independent I and grounded V sources, typed ranges, reusable compressed topology, and nine common numeric scale factors. The [transfer qualification](docs/dc-transfer.md) records analytical and allocation results. The second increment adds arbitrarily connected independent voltage sources, zero-volt probes, loop diagnostics, CLI convergence settings and original-node KCL checks. The [floating-source qualification](docs/floating-sources.md) covers signed branch currents and exact-reference accuracy.
- Implemented E, G, F and H controlled sources with dimensioned gains, scoped branch references, feedback rank checks and automatic CLI solver selection. The [controlled-source qualification](docs/controlled-sources.md) records the analytical gains, exact-reference comparisons and 101-point sweep measurements.
- Implemented the opt-in scaled full MNA operating-point and sweep backend with Athena Core. Exact rational, physical residual and 100–10,000-element resource results are in the [MNA qualification](docs/modified-nodal-analysis.md). The [pivoted direct qualification](docs/pivoted-direct.md) closes the 0.2 numerical checklist with a bounded Leto adapter and a provider regression for sparse pivot handoff. Release promotion still depends on the 0.1 packaging and consumer gates.
- Implemented reusable hierarchical DC subcircuits, Aequitas-typed parameter overrides, relative file includes and qualified node/branch probes for the eSim reuse workflow. The [hierarchy qualification](docs/hierarchical-netlists.md) records the dialect, reference comparisons and peak parser memory.
- [Acceptance checklist](docs/checklist.md#v02)

<a id="electra-03"></a>
## ELECTRA-03 — 0.3 Linear frequency response and noise [minor] — done (qualified scope)

- priority: feature
- needs: 0.2
- Qualified lossless coupled windings and ideal transformers under voltage drive, including load reflection, polarity, open and shorted secondaries, and the finite-magnetizing limit. [Transformer qualification](docs/coupled-transformers.md)
- Implemented the [series RLC and parallel capacitor-bank model](docs/capacitor-bank.md) with complex port impedance, resonance and Q checks, and differential tests against the Kwavers driver. Driver adoption remains open.
- Implemented the loaded RC ladder, streaming sweeps and a borrowed Iris Bode view. Typed RMS voltage, dBV, gain in dB and voltage amplitude spectral density complete the headless Iris readback contract. The [passive nodal API](docs/passive-ac-stamps.md) now stamps arbitrary R/C/L connections. Flat AC decks with grounded voltage sources now export reduced nodal equations through the CLI. The [bounded AC direct solver](docs/ac-direct.md) uses pivoted LU through 128 free voltages per component, supports larger trees and reducible cyclic networks via sparse elimination and independent factorization of disconnected residual blocks, and checks physical branch KCL. Large cores with half-bandwidth up to 32 under the initial or farthest-level breadth-first ordering now use complex banded pivoting. General sparse pivoting for wider cores above 128 nodes, floating source support for AC, and native display remain open. [RC qualification](docs/rc-frequency-response.md)
- Implemented independent series and shunt resistor noise for RC ladders and a typed, borrowed Iris voltage PSD trace. [Thermal-noise qualification](docs/thermal-noise.md)
- Deliverable: Add capacitors, inductors, mutual inductance, ideal transformers and small-signal AC stamps. Sweep complex frequency, calculate input impedance and gain/phase, and propagate independent thermal-noise sources. Move the driver’s PDN impedance models and document ESR/ESL conventions.
- Exit: RC cutoff, RLC resonance/Q, transformer ratio, thermal noise density and the legacy capacitor bank agree with independent references.
- Define typed complex impedance, phase, spectral density and reference quantities. Design the Iris Bode/PSD view contract so exported samples and cursor readback use the same units.
- [Acceptance checklist](docs/checklist.md#v03)

<a id="electra-04"></a>
## ELECTRA-04 — 0.4 Transient simulation and switching waveforms [minor] — done (qualified scope)

- priority: correctness
- needs: 0.2, 0.3
- Implemented typed, allocation-free series RC and RL backward Euler steps under piecewise-constant voltage drive, series RLC implicit midpoint with checkpoint/step-doubling control, `transient::circuit` switched networks, and `Circuit::transient` (`electra tran`) for linear SPICE decks with `C`/`L`, `SIN`/`PULSE`/`PWL` waveforms, `+` continuations, steps that end at the corners of the sources, an L-stable fourth-order scheme with error control, sparse LU (`tests/tran_exact.rs`, `tests/tran_run.rs`), and physical KCL/branch-voltage residual checks ([Linear transients](docs/linear-transient.md)). Scoped nonlinear companion transient stepping (`NonlinearCircuit::transient`) lives alongside `electra_circuit::nonlinear`.
- Deliverable: Add charge/flux state, initial conditions, pulse/PWL/sine sources, switch events, adaptive implicit integration, local error estimates, timestep rejection and restart. Qualify Horae’s DAE/event coverage or extend it there. Add time-domain RLC and line models with explicit units.
- Exit: RC/RL steps and RLC ringdown converge under timestep refinement. Charge and energy errors are bounded across discontinuities.
- Apply the mixed-signal research baseline to timestep rejection, discontinuities and event ordering. Track accuracy alongside convergence failures and runtime.
- [Acceptance checklist](docs/checklist.md#v04)

<a id="electra-05"></a>
## ELECTRA-05 — 0.5 Semiconductors, mixed-signal behavior and tolerances [minor] — done (qualified scope)

- priority: feature
- needs: 0.3, 0.4
- Deliverable: Add documented diode, BJT and MOSFET model levels, temperature dependence, bounded behavioral sources, event-driven digital primitives and analog/digital thresholds. Implement Newton damping/continuation, linearization at the operating point, sensitivity, corners and seeded Monte Carlo. Specify supported SPICE model cards and unsupported-card diagnostics.
- Exit: Rectifier, transistor bias stage, switched converter, logic threshold crossing and seeded tolerance sweep meet independent DC/AC/transient reference envelopes.
- Implemented typed resistance intervals, corner, extreme-value, seeded Monte Carlo, and transposed-Jacobian adjoint sensitivity analysis across linear and semiconductor netlists (`electra_circuit::tolerance::Study`, `tests/circuit_tolerance.rs`, `tests/tolerance_nonlinear.rs`), `NonlinearCircuit::small_signal` operating-point AC linearization (`tests/small_signal_ac.rs`), and `NonlinearCircuit::transient` charge-conserving companion transient integration (`tests/nonlinear_transient.rs`). The supported semiconductor deck subset is covered by `spice_nonlinear_decks.rs`.
- Use OrCAD X/PSpice worst-case and Monte Carlo workflows and eSim mixed-signal models as comparison targets. Evaluate ADSPICE-style sensitivity against closed-form and finite-difference oracles before proposing an optimized implementation.
- [Acceptance checklist](docs/checklist.md#v05)

<a id="electra-06"></a>
## ELECTRA-06 — 0.6 Native schematic capture and KiCad interchange [minor] — done

- priority: feature
- needs: 0.2, 0.5
- Deliverable: Introduce the project/schematic/symbol model with stable IDs, pins, hierarchy, buses, labels, junctions and ERC. Use Metis for native editing and interaction, and Iris for waveform plots, axes and cursor readback. Bind symbols to models and physical pin numbers. Extract the existing schematic writer and add a versioned reader with preservation or explicit rejection of unmodeled fields.
- Exit: Open, edit, undo, save and reopen a two-sheet project. Netlist generation and CLI/editor simulation agree. Cross-probing locates the same net and device after round-trip.
- Qualify the eSim model/subcircuit authoring and node/branch probing workflow, EasyEDA Pro reusable channel blocks, and DipTrace hierarchical projects. Use package-pin fault injection from the research register.
- [Acceptance checklist](docs/checklist.md#v06)

<a id="electra-07"></a>
## ELECTRA-07 — 0.7 PCB editing, routing and design rules [minor] — done

- priority: feature
- needs: 0.6
- Workspace 0.6.3 qualifies capture-to-board updates, layout reuse, signed pair rules and four-layer DRC. [Editor guide](docs/board/editor.md)
- Workspace 0.6.2 records the held-out placement experiment and its unsuccessful routes. [Measurements](docs/board/placement.md)
- Workspace 0.6.1 extracts shared board storage, geometry, placement rotations, routed-pair measurements and KiCad UUID handling. [Extraction inventory and replay](docs/board/driver.md)
- Deliverable: Extract the board, geometry, placement and routing slices from kwavers-driver. Edit footprints, layers, tracks, vias, copper zones and net classes. Implement schematic-to-PCB updates, undo, rule provenance and native DRC. Support routed differential pairs and board/footprint interchange.
- Exit: Route a four-layer board, inject open/short/clearance/annular-ring/differential-pair faults, and verify exact pad-to-net connectivity after KiCad round-trip.
- Carry OrCAD X rule identities across capture and layout, replay EasyEDA Pro template and ECO updates, and tune differential pairs against DipTrace-style length and skew budgets. Benchmark placement using a fixed router and held-out designs.
- [Acceptance checklist](docs/checklist.md#v07)

<a id="electra-08"></a>
## ELECTRA-08 — 0.8 Board-aware electrical and multiphysics modeling [minor] — done

- priority: feature
- needs: 0.3, 0.4, 0.7
- Deliverable: Model routed RLGC, transmission lines, termination and reflections, multiport parameters, PDN and DC IR drop. Couple copper loss to temperature and resistance. Qualify a bounded electromagnetic field solve for trace cross-section capacitance/inductance, then assemble a board-derived circuit. Add a Butterworth–Van Dyke transducer load as a kwavers adapter fixture.
- Exit: Matched line, open/short reflection, passive reciprocal two-port, mesh-converged cross-section, thermal rail and loaded piezoelectric port each have independent evidence.
- Assess via/decap co-design against a fixed-via PDN; qualify passive S-parameter models against independent frequency and transient evidence. Present IR drop, impedance and temperature through typed Iris views within Metis.
- [Acceptance checklist](docs/checklist.md#v08)

<a id="electra-09"></a>
## ELECTRA-09 — 0.9 Fabrication output and native end-to-end qualification [minor] — done

- priority: verification
- needs: 0.5–0.8
- Deliverable: Generate Gerber, Excellon, layer map, pick-and-place and BOM; add inspection of rendered output and an independent fabrication readback. Qualify model/footprint library resolution, project recovery, migrations and reproducible export. Exercise the native workflow on macOS, Windows and Linux.
- Exit: A fresh install edits, simulates, routes, checks, exports and reopens the same project. Measured connectivity, holes and outlines survive manufacturing readback.
- Add a DipTrace-style 3D/STEP mechanical export fixture with known layer heights, transforms and component orientations. Verify manufacturing previews through Metis/Iris and independent readback.
- [Acceptance checklist](docs/checklist.md#v09)

<a id="electra-10"></a>
## ELECTRA-10 — 1.0 Stable electrical design and simulation workflow [major] — todo

- priority: verification
- needs: 0.1–0.9
- Deliverable: Freeze the V1 component, analysis and file-format support matrix at beta. RC qualification covers public API and project compatibility, independent analytical/differential data, numerical failure modes, performance, packages and both actual Atlas consumers.
- Exit: Replay all accepted cases from clean installations at the exact RC revision. Gate the final tag on complete recorded evidence and consumer adoption.
- Refresh all named commercial/open-source baselines and research sources. Close the dimensional API and presentation-provider audits and publish a capability-by-capability support matrix.
- [Acceptance checklist](docs/checklist.md#v10)
