# Release workload resource budgets

These budgets bind the pinned 0.8.0 release workloads on the named Windows and
Linux machines. They are hardware-specific capacity checks, not cross-machine
performance claims. The measurement driver is
[`scripts/measure-resource-budgets.py`](../scripts/measure-resource-budgets.py).
It builds release artifacts once, records their exact paths and revision, then
runs those artifacts directly so compilation is outside every sample.
The manifest also records SHA-256 identities for every direct executable,
script and KiCad CLI entry and rejects replacement before any sample.

## Pinned workloads

| Workload | Normal entry point | Correctness evidence in every sample |
| --- | --- | --- |
| 10,000-element linear circuit | `mna_profile 10000 mna` | The 101-point MNA sweep checks driven and stationary cells, source currents, KCL and source-voltage residuals. The driver also rejects nonfinite output or a residual above `1e-10` A/V. |
| Nonlinear suite | Release test binaries `diode_iv`, `transistor_reference` and `power_startup` | All seven accepted tests must run: the ngspice diode, NPN, NMOS and common-source references; half-wave rectifier and synchronous buck startup; and distinct nonlinear failure modes. |
| Four-layer board | `integrations/kicad-board/verify.py` with the release pin-table, pair and copper binaries | The replay checks the four-layer stack, ECO and undo, five injected and repaired physical faults, IPC-2581 stack export, save/reopen identity, native and KiCad DRC, footprint export and the final acceptance marker. |

The nonlinear suite is one sequential workload: elapsed time is the sum of its
three test processes and peak memory is the largest process-tree observation.
The board replay includes every Python, KiCad and Rust descendant in its Windows
Job Object.

## Windows calibration

Revision `f0580f8f33d1715f57365d32888c6a7cce7d4dc4` was measured on Windows 11
build 26340, an Intel Core Ultra 9 285K with 24 cores and 24 logical processors,
40 MiB reported L2 cache, 36 MiB reported L3 cache, 31.70 GiB physical memory
and 4 KiB memory pages. The release compiler was Rust 1.97.0
(`2d8144b78`); the board replay used KiCad 9.0.2 with its Python 3.11.5 runtime.

Each workload received one unreported warm-up. Five calibration repetitions
then ran in rotating workload order. The table reports the full observed
minimum, median and maximum. Windows memory is the Job Object's aggregate peak
committed bytes, expressed here in MiB. It is not resident set size (RSS).

| Workload | Elapsed min / median / max | Peak committed min / median / max |
| --- | ---: | ---: |
| Linear circuit | 29.761 / 30.998 / 31.255 ms | 8.184 / 8.188 / 8.188 MiB |
| Nonlinear suite | 50.759 / 54.690 / 67.103 ms | 0.938 / 0.957 / 0.969 MiB |
| Four-layer board | 14.203 / 14.895 / 17.117 s | 291.773 / 291.930 / 292.793 MiB |

The engineering capacity policy is fixed in the driver. First, integer ceiling
division rounds each maximum to a count of 1 ms elapsed-time quanta or 1 MiB
memory quanta. Second, the policy selects the strictly larger power-of-two
quantum count. For example, 31.255 ms becomes 32 one-millisecond quanta, then
64 ms; merely rounding up to a power of two would yield 32 ms and would not
provide the declared headroom. The memory unit is an integral set of 256 4-KiB
pages. These capacities are not confidence intervals or population bounds.

| Workload | Elapsed budget | Peak committed budget | Required return status |
| --- | ---: | ---: | ---: |
| Linear circuit | 64 ms | 16 MiB | 0 |
| Nonlinear suite | 128 ms | 2 MiB | 0 |
| Four-layer board | 32.768 s | 512 MiB | 0 |

Three held-out repetitions ran after a separate warm-up and all passed those
limits with status zero.

| Workload | Held-out elapsed min / median / max | Held-out peak committed min / median / max |
| --- | ---: | ---: |
| Linear circuit | 31.940 / 33.346 / 38.123 ms | 8.188 / 8.195 / 8.199 MiB |
| Nonlinear suite | 59.434 / 79.550 / 80.918 ms | 0.945 / 0.949 / 0.973 MiB |
| Four-layer board | 16.060 / 16.476 / 16.714 s | 292.133 / 292.184 / 292.391 MiB |

An earlier Windows probe recorded 70,649,800 ns (70.650 ms) for the linear
fixture and returned zero. That sample exceeded the subsequently derived 64 ms
capacity. The probe recorded no warm-up count, so its startup conditions are unknown.

## Linux hosted calibration

The [fixed hosted run](https://github.com/ryancinsight/electra/actions/runs/46196411203)
is tied by its metadata to candidate head
`6e004dc1f9afd45146e376e3512d9a5b87ebe5f7`; its artifact manifest records the
tested pull-request merge revision. It ran in Debian 13 on a hosted Intel Xeon
6975P-C exposing two cores and four logical processors, 4 MiB L2, 480 MiB L3
and 4-KiB pages. Rust was 1.97.0, KiCad was 9.0.2, Valgrind was 3.24.0 and
Python was 3.13.5.

The run used one unreported warm-up, five calibration repetitions and one
separate warm-up followed by three held-out repetitions. Linux memory is the
maximum of nominal 1-ms `/proc` process-group resident-set-size samples and the
root process's `wait4` high-water value. Each `/proc` scan adds work beyond the
nominal interval, and finite sampling can miss a shorter-lived aggregate peak.
This resident-memory metric is not Windows committed memory.

| Workload | Calibration elapsed min / median / max | Calibration peak resident min / median / max |
| --- | ---: | ---: |
| Linear circuit | 23.563 / 23.661 / 23.910 ms | 22.797 / 23.383 / 23.383 MiB |
| Nonlinear suite | 9.763 / 9.899 / 10.066 ms | 22.797 / 23.383 / 23.383 MiB |
| Four-layer board | 12.841 / 12.905 / 12.985 s | 549.754 / 553.648 / 555.934 MiB |

The same integer capacity derivation used for Windows produced these Linux
limits before the holdout samples ran:

| Workload | Elapsed budget | Peak resident budget | Required return status |
| --- | ---: | ---: | ---: |
| Linear circuit | 32 ms | 32 MiB | 0 |
| Nonlinear suite | 16 ms | 32 MiB | 0 |
| Four-layer board | 16.384 s | 1,024 MiB | 0 |

Every held-out sample returned status zero and remained within both limits.

| Workload | Held-out elapsed min / median / max | Held-out peak resident min / median / max |
| --- | ---: | ---: |
| Linear circuit | 23.477 / 23.574 / 23.616 ms | 22.777 / 23.301 / 23.301 MiB |
| Nonlinear suite | 9.743 / 9.787 / 9.839 ms | 22.777 / 22.777 / 23.301 MiB |
| Four-layer board | 12.738 / 12.875 / 12.893 s | 550.863 / 554.250 / 555.406 MiB |

These wall times describe this hosted cohort. Shared-runner scheduling and
machine assignment prevent treating them as cross-machine throughput bounds.

## Allocation accounting

Timing and memory use uninstrumented release executables. Allocation traffic is
measured separately on the exact Linux release entry points with Valgrind DHAT
in heap mode and `--trace-children=yes`; instrumented wall time is discarded.
The [DHAT manual](https://valgrind.org/docs/manual/dh-manual.html) defines
total allocated bytes and blocks. The raw heap profiles record those totals as
`tb` and `tbk` per program point. The parser sums them across points and then across
the distinct per-process JSON profiles. It fails on a missing profile once the
workload's observed process count is pinned. Raw DHAT JSON, Valgrind text logs
and application output remain in the workflow artifact on success or failure.
DHAT is an allocation profiler; this measurement provides no memory-safety
evidence. Its allocation events are not the Windows Job Object metric and not
resident memory.

The [first successful baseline run](https://github.com/ryancinsight/electra/actions/runs/46193885185)
completed on Debian 13 with Valgrind 3.24.0. The hosted machine exposed four
logical processors of an Intel Xeon Platinum 8573C, 4 MiB L2, 260 MiB L3 and
4-KiB pages. Rust was 1.97.0 and KiCad was 9.0.2. Its verified job log records:

| Workload | Allocation calls | Allocated bytes | Process profiles |
| --- | ---: | ---: | ---: |
| Linear circuit | 27,652 | 11,457,695 | 1 |
| Nonlinear suite | 714 | 105,372 | 3 |
| Four-layer board | 14,486,074 | 2,853,525,950 | 56 |

Before the next hosted run, the same engineering capacity policy used for the
native measurements was applied independently to allocation calls and bytes.
Calls use a one-call quantum. Bytes use a 1-MiB quantum. Each baseline maximum
is first rounded up to an integer number of quanta, then to the next strictly
larger binary quantum count:

| Workload | Call ceiling | Allocated-byte ceiling |
| --- | ---: | ---: |
| Linear circuit | 32,768 | 16,777,216 |
| Nonlinear suite | 1,024 | 2,097,152 |
| Four-layer board | 16,777,216 | 4,294,967,296 |

These are capacity limits derived from the first observed cohort, not
confidence intervals. The allocation collector writes the exact observed
totals before enforcing them, so an unfavorable holdout remains in the
artifact.

The [fixed run and its `electra-resource-allocations` artifact](https://github.com/ryancinsight/electra/actions/runs/46196411203)
form the untouched holdout. Independent download and parsing found exactly one
linear, three nonlinear and 56 board DHAT JSON profiles, each with its matching
Valgrind log. Re-aggregation of every `tb` and `tbk` field reproduced the
summary exactly. Every workload remained below both predeclared ceilings:

| Workload | Calls observed / ceiling | Bytes observed / ceiling | Profiles |
| --- | ---: | ---: | ---: |
| Linear circuit | 27,652 / 32,768 | 11,457,695 / 16,777,216 | 1 |
| Nonlinear suite | 714 / 1,024 | 105,372 / 2,097,152 | 3 |
| Four-layer board | 14,491,945 / 16,777,216 | 2,847,721,988 / 4,294,967,296 | 56 |

The process counts are mandatory workflow inputs, so an omitted child profile
fails before aggregation. The baseline artifact exposed only its machine record
because the container and host temporary paths differed. The fixed workflow
staged the manifest, native calibration, derived budgets, holdout, allocation
summary, all raw DHAT JSON, text logs and application output into one workspace
directory before upload.

Two contrary native attempts,
[46195688666](https://github.com/ryancinsight/electra/actions/runs/46195688666)
and [46195927249](https://github.com/ryancinsight/electra/actions/runs/46195927249),
emitted `[Errno 3] No such process` during `/proc` sampling before DHAT began,
so neither supplies an allocation holdout. The fixed scanner treats only a
vanished member (`ENOENT` or `ESRCH`) as a race; malformed records and other
operating-system errors remain failures.

The earlier [Memcheck diagnostic run](https://github.com/ryancinsight/electra/actions/runs/46193230160)
reached the fifth injected board-fault repair, then the KiCad IPC-2581
subprocess returned status 101 under Memcheck. That workflow version did not
retain its per-process logs, so the specific reported memory error is
unavailable and no root-cause or memory-safety conclusion follows from the
failed run. It is contrary diagnostic evidence, not an allocation measurement.

The manual, path-scoped
[`resource-allocations.yml`](../.github/workflows/resource-allocations.yml)
records the Linux CPU, operating system, page size, Rust, KiCad and Valgrind
versions beside the allocation totals. Its artifact is the evidence source for
Linux allocation budgets; the Windows timing table does not imply Linux
throughput.

## Workspace 0.9.0 capacity replay

At workspace commit `19ace5b7001efcba9b2b6aa8584023a82ad96c96` the
three new holdout samples per workload fit the previously recorded Linux
limits. Both runs report the Xeon 6975P-C, four logical CPUs, KiCad 9.0.2,
Rust 1.97.0 and Valgrind 3.24.0. The table gives the largest of three native
measurements and the separately instrumented allocation totals. All nine
native processes or process groups returned zero. [Workspace 0.9.0 run](https://github.com/ryancinsight/electra/actions/runs/46217819491)
· [Earlier limits](https://github.com/ryancinsight/electra/actions/runs/46196411203)

| Workload | Maximum elapsed / limit | Maximum sampled RSS / limit | Allocation calls | Allocated bytes |
| --- | ---: | ---: | ---: | ---: |
| 10k-element linear circuit | 25.061 / 32 ms | 23.30 / 32 MiB | 27,652 | 11,457,695 |
| Nonlinear suite | 11.331 / 16 ms | 23.30 / 32 MiB | 714 | 105,372 |
| Four-layer board | 13.183 / 16.384 s | 554.61 / 1,024 MiB | 14,492,422 | 2,847,966,640 |

### Three-board candidate

The [three-board revision](https://github.com/ryancinsight/electra/commit/453abd880e2583a16e22718381f86d2fab17746a) passed all 18 held-out capacity checks on the previously specified Windows Core Ultra 9 285K and Linux Xeon 6975P-C host classes. Each workload ran once for warm-up, then three times per host. All returned zero. Windows reports peak committed memory from the Job Object. Linux reports process-group RSS under the sampling method above. The table compares the worst observations with the pre-existing ceilings. [Linux samples and raw heap profiles](https://github.com/ryancinsight/electra/actions/runs/46223578672)

| Host and workload | Max elapsed / limit | Max memory / limit |
| --- | ---: | ---: |
| Windows, linear | 33.911 / 64 ms | 8.29 / 16 MiB |
| Windows, nonlinear | 75.599 / 128 ms | 0.96 / 2 MiB |
| Windows, board | 15774.202 / 32768 ms | 294.76 / 512 MiB |
| Linux, linear | 24.861 / 32 ms | 23.30 / 32 MiB |
| Linux, nonlinear | 9.878 / 16 ms | 23.30 / 32 MiB |
| Linux, board | 12815.122 / 16384 ms | 552.37 / 1024 MiB |

The 60 raw Linux DHAT profiles sum to 27,652 calls and 11,457,695 bytes for the linear solve, 714 calls and 105,372 bytes for the nonlinear suite, and 14,492,422 calls and 2,847,960,744 bytes for the board. Each total fits the call and byte ceilings above.

The release CLI passed 30,720 voltage and current comparisons with an independent rational modified-nodal-analysis solution across flat and hierarchical controlled-source sweeps under both documented tolerance settings. The largest absolute discrepancies were 4.238 × 10⁻¹² V and 4.969 × 10⁻¹³ A. Six rebuilt crate archives matched their SHA-256 digests, source revision and locked dependency checksums. An offline Windows installation from those archives returned 6 V and 3 mA on the packaged divider. The source-qualified dependency graph contains nine inherited third-party versions. [Rational comparison procedure](modified-nodal-analysis.md) · [Verified archives and checksums](https://github.com/ryancinsight/electra/actions/runs/46224546149)

## Reproduction

All output paths below are session scratch paths outside the repository. Run
each command through the Atlas bounded runner with a deadline that covers the
declared repetitions.

```text
python scripts/measure-resource-budgets.py prepare --target-dir D:/atlas/target --kicad-bin <kicad-bin> --kicad-python <kicad-python> --output <scratch>/manifest.json
python scripts/measure-resource-budgets.py sample --manifest <scratch>/manifest.json --phase calibration --warmups 1 --repetitions 5 --output <scratch>/calibration.json
python scripts/measure-resource-budgets.py derive --calibration <scratch>/calibration.json --output <scratch>/budgets.json
python scripts/measure-resource-budgets.py sample --manifest <scratch>/manifest.json --phase holdout --warmups 1 --repetitions 3 --budgets <scratch>/budgets.json --output <scratch>/holdout.json
```

## Local measurement workbench (unverified baseline)

The two release profilers below are local measurement instruments, not CI gates: wall time is machine-specific and the budgets above are tied to the named calibration hosts. They reproduce the pinned workloads from a release build so compilation is outside every sample.

| Profiler | Command | What it measures |
|---|---|---|
| `crates/electra-network/examples/relaxation_profile.rs` | `cargo run --release --example relaxation_profile -p electra-network -- NODES REPEATS` | Anchored Gauss–Seidel relaxation solve (grounded DC decks). Reuses potentials/rhs/scale buffers; allocation-free per solve. |
| `crates/electra-circuit/examples/mna_profile.rs` | `cargo run --release --example mna_profile -p electra-circuit -- ELEMENTS mna` | Athena GMRES MNA sweep (the pinned 10 k-element linear circuit). Reuses the Krylov workspace across all 101 points. |

Local baseline on this host (Rust 1.97.0 release, not the CI calibration host; for comparison only):

| Workload | Measured | Reference budget |
|---|---|---|
| Relaxation, 100 nodes | 8.17 ms per point | structural (no CI budget) |
| MNA sweep, 10 k elements / 101 points | 13.28 ms total | 32 ms (Linux) / 64 ms (Windows) |
| Reduced sweep, 10 k elements / 101 points | 10.48 ms total | 32 ms (Linux) / 64 ms (Windows) |

All three hot paths compile to allocation-free loops and remain within the declared capacity ceilings. Regression confirmation is a clean release build plus these profilers; criterion adoption is deferred pending dependency vetting (no new dependency is introduced here).

## Prepared DC network storage in 0.9.2

Electra now borrows one original branch per fixed–free connection. On a 64-bit host each entry occupies 8 bytes versus 24 for two repeated node indices and a conductance. Compilation fills the compressed adjacency rows in branch order using the offsets themselves as write cursors. It explores one anchored component at a time. Matrix sums, fixed-source contributions and signed branch fluxes retain their previous addition order.

Every sweep still checks physical flow balance. Once a free node fails its tolerance, the solver continues checking the absolute flow scales for arithmetic failures. Each absolute scale bounds the magnitude of the corresponding signed partial balance, since both accumulate the same fluxes in the same order. Conservative candidates and the final exhausted sweep still compute the maximum across all free nodes. Tests cover an overflow at a fixed node after an earlier node has failed tolerance, and a later residual larger than the first failure. [Regression cases](../crates/electra-network/tests/topology_order.rs)

The following release measurements used Rust 1.97.0 on macOS arm64. For each workload the 0.9.1 lock-repair tree at `cd47f0d` and the candidate alternated order over 11 measured executions following a warm-up. The 100-node ladder had identical sweep counts. Both 10,000-free-node runs had identical printed voltage checksums. These are same-host medians, independent of the Linux release capacity limits.

| Workload | 0.9.1 | 0.9.2 |
| --- | ---: | ---: |
| 100-node ladder, time per solve | 5.441 ms | 5.237 ms |
| 101 DC points, one prepared topology | 121.422 ms | 116.392 ms |
| 101 DC points, rebuild per point | 135.286 ms | 133.443 ms |
| Solver-owned live bytes after preparing the 10,000-free-node chain | 1,130,001 | 970,001 |
| Heap allocations during one prepared solve | 0 | 0 |

The counting system allocator started after input construction. The 160,000-byte reduction equals 16 bytes for each of the 10,000 fixed–free branches. A paired binary comparison also exercised 320 generated connected networks with mixed endpoint orientations, parallel branches, changing fixed potentials and four iteration budgets. All 352 accepted points matched bit for bit in potentials, reactions and maximum residual. The 928 exhausted budgets matched in sweep count and residual.

```sh
cargo build --release --locked -p electra-network --examples
target/release/examples/relaxation_profile 100 3
target/release/examples/transfer_profile 10000 prepared
target/release/examples/transfer_profile 10000 rebuild
```

## Coupled voltage sweeps in 0.9.4

A reduced DC voltage sweep now uses the same compensated, deck-ordered current stamps as a one-shot solve. With three 1 Ω resistors joining a free node to +10¹⁶ V, the swept input, and −10¹⁶ V, Kirchhoff's current law gives one third of the swept voltage. At −1 V the 0.9.2 sweep reported 0 V. The repaired sweep and a separately prepared operating point both give −0.3333333333333333 V. The tests also cover a small current between cancelling bias and resistor stamps, a reversed source, descendant voltages, unchanged groups and a later sample that overflows. [Regression fixtures](../crates/electra-circuit/tests/voltage_sources/cancellation.rs)

The first sample evaluates the whole circuit. Later samples update the section of the voltage tree containing the swept source and its descendants. Resistor contributions preceding the first varying offset remain invariant. For rows shared with the remaining branches, the sweep restores both parts of the compensated prefix before replaying the suffix. Rows first encountered in the suffix need only an index. A short prefix uses full compensated assembly when restoring its rows would cost more row visits than there are prefix branches. The circuit's projection buffer supplies the workspace for stamping.

The timings below include preparation and all 101 checked points in a release build on macOS arm64 with Rust 1.97.0. The baseline was `0014a4a9`. Both builds used the same profiler, one warm-up and 15 measured runs per version with alternating order. Each run checked the driven and stationary cells, currents and sample count. A separate counting-allocator run added a 10⁻¹⁸ A independent bias into the first cell and measured live solver bytes after preparation, excluding parsing and the input circuit. Both versions performed zero heap allocations while advancing the 101 points.

| Driven cell of 2,500 | 0.9.2 median | 0.9.4 median | 0.9.2 live bytes | 0.9.4 live bytes |
| --- | ---: | ---: | ---: | ---: |
| First | 9.727 ms | 10.654 ms | 902,653 | 882,645 |
| Middle (index 1,249) | 9.581 ms | 9.117 ms | 902,653 | 892,725 |
| Last | 9.529 ms | 7.617 ms | 902,653 | 882,725 |

With the driven cell first, every resistor stamp needs replay and compensated summation costs 9.5% on this fixture. The middle and last positions took 4.8% and 20.1% less time. The existing Windows and Linux MNA budgets use a separate solver.

```sh
cargo build --release --locked -p electra-circuit --example mna_profile
target/release/examples/mna_profile 10000 reduced 0
target/release/examples/mna_profile 10000 reduced 1249
target/release/examples/mna_profile 10000 reduced 2499
```

## Candidate replay from the 0.9.4 source

Candidate `3c9c3f7ceaf8055db7eba626639e316a18f98b9f` changes three
Markdown documents from the registered source `b17666d830a6e36337ff692e75d5f791e130ac29`.
Both commits have identical Rust, manifests and lockfiles.
Rust 1.97.0 passed warning-denied Clippy and Rustdoc, 197 Nextest cases
and 13 doctests on Windows. The release CLI matched all 6,144 operating
point and 30,720 sweep probes on flat and hierarchical controlled-source
decks at both tolerance settings. The largest discrepancies were
4.238 × 10⁻¹² V and 4.969 × 10⁻¹³ A. [Exact rational method](modified-nodal-analysis.md)
· [Frozen beta API and rebuilt packages](https://github.com/ryancinsight/electra/actions/runs/46672926753)

Linux native holdouts measured three samples per workload on an AMD EPYC
9V45 host. Windows holdouts measured three samples on the Core Ultra 9 285K host
with the official KiCad 9.0.2 Windows binaries and Python 3.11.5. Each workload used one warm-up and the unchanged
acceptance oracle. Every measured sample fit the original ceilings.
The earlier Linux calibration used a Xeon host, so the EPYC times
describe this run's capacity. [Exact Linux run](https://github.com/ryancinsight/electra/actions/runs/46672926658)

| Host and workload | Max elapsed / limit | Max memory / limit |
| --- | ---: | ---: |
| Windows, linear | 34.456 / 64 ms | 8.273 / 16 MiB committed |
| Windows, nonlinear | 92.524 / 128 ms | 0.969 / 2 MiB committed |
| Windows, board | 17,014.895 / 32,768 ms | 311.152 / 512 MiB committed |
| Linux, linear | 21.017 / 32 ms | 23.379 / 32 MiB RSS |
| Linux, nonlinear | 10.589 / 16 ms | 23.379 / 32 MiB RSS |
| Linux, board | 11,917.541 / 16,384 ms | 556.469 / 1,024 MiB RSS |

The Linux DHAT totals also fit the existing call and byte ceilings.
The linear solve used 27,656 calls and 11,457,831 bytes, the nonlinear
suite used 714 calls and 105,372 bytes, and the board used 14,492,457
calls and 2,847,972,026 bytes. The profile counts were one, three,
and 56. The Windows board run used the extracted KiCad installer after
verifying its SHA-256 against the [WinGet 9.0.2 manifest](https://github.com/microsoft/winget-pkgs/blob/master/manifests/k/KiCad/KiCad/9.0.2/KiCad.KiCad.installer.yaml#L17-L20).
[Windows sample receipt](https://github.com/ryancinsight/electra/pull/111)
· [Three-host functional replay](https://github.com/ryancinsight/electra/actions/runs/46598568458)

All six published Electra 0.9.4 archives match the sparse-index SHA-256
and the complete compressed bytes from the registered source's hosted
build. Each archive's Git source and package path match the reviewed
workspace. [Registered-source archive receipt](https://github.com/ryancinsight/electra/actions/runs/46592731186)
· [Released consumer status](../integrations/README.md#source-pinned-consumers)

## Compact network topology in 0.9.7

The prepared DC solver chooses its CSR layout once from the validated node count and directional-neighbour count. The compact layout uses 16 bytes per free row and 12 bytes per directional neighbour on macOS arm64, down from 24 and 16 bytes. An oversized topology uses machine-word indices. One generic assembly, anchor check and relaxation path preserves the original row and branch order in both layouts. The compact entry round-trips the full conductance bits without taking an unaligned reference. Boundary terms and physical residual checks continue to use the original branches.

The test layouts have 40,000 nodes each. They connect consecutive nodes in a chain, connect the horizontal and vertical neighbours of a 200 × 200 mesh, or connect each leaf to the fixed hub of a star. Each fixture prescribes every eleventh node. Branch conductance is 0.5 + 0.25 × (from mod 13 + to mod 7) S. Prescribed voltages are the node index modulo 7 in volts. A 1 mA injection is supplied at node indices congruent to 1 modulo 13.

Timing uses Rust 1.97.0 release builds on macOS arm64 with both solvers linked into one benchmark process. Both trials alternate the starting version across 44 measured pairs, each averaging 16 operations per version. One operation prepares a fresh solver or completes one relaxed sweep with its physical residual evaluation. The table shows the range of median paired elapsed changes from the two trials. Peak allocated bytes were measured separately around preparation and exclude the input fixture. Each prepared solve allocated zero times.

| Fixture | Branches | 0.9.6 peak bytes | 0.9.7 peak bytes | Preparation elapsed change | Solve elapsed change |
|---|---:|---:|---:|---:|---:|
| Chain | 39,999 | 3,298,128 | 2,745,416 | −4.1% to −3.2% | −18.2% to −18.1% |
| Mesh | 79,600 | 4,392,536 | 3,580,624 | −4.4% to −3.5% | −21.2% |
| Star | 39,999 | 2,483,616 | 2,192,712 | −3.8% to −2.8% | −1.4% to +0.9% |

A seeded replay compared both versions on 2,048 networks with mixed branch orientation, prescribed boundaries, subnormal conductances and repeated solves with changed voltages. The serialized potentials, reactions, maximum residuals, sweep counts and error indices matched byte for byte. The topology regression also exercises the compact and machine-word assembly and sweep paths on the same fixture.

## Rank assembly storage in 0.9.8

Branch-ordered network assembly and controlled-source MNA rank verification
use the same in-place CSR cursor. The offset vector holds row degrees, then
write positions, then final offsets. Rank elimination also stores only the
exclusive end and scaling value for each saved pivot. The preceding end marks
the next row's start. Both changes preserve stamp and elimination order.

The table compares 0.9.7 and 0.9.8 release builds on macOS arm64 with Rust 1.97.0
using the ten-element controlled-source cell from the [MNA profiler](../crates/electra-circuit/examples/mna_profile.rs).
A direct-factor benchmark stops at the factorization callback to isolate
system assembly and rank verification. The inputs are parsed ahead of time.
Timing compares 44 measured, order-alternating pairs in the same process.
Peak live bytes and allocation counts were measured in separate calls.

| Elements | 0.9.7 peak bytes | 0.9.8 peak bytes | Peak reduction | 0.9.7 / 0.9.8 allocations | Median paired elapsed change |
|---|---:|---:|---:|---:|---:|
| 1,000 | 125,184 | 118,784 | 5.1% | 20 / 19 | +0.4% |
| 10,000 | 1,324,704 | 1,260,704 | 4.8% | 24 / 23 | −1.1% |
| 50,000 | 6,426,528 | 6,106,528 | 5.0% | 26 / 25 | −2.6% |

Full sweep preparation also removes one allocation at each size. Its peak
is set by the later Krylov workspace and remained the same across these
fixtures. Median paired preparation times fell by 0.8–1.5%.

## Compact pivot ownership in 0.9.9

MNA rank verification uses 32-bit pivot owners when the node and branch-current
dimension fits. A machine-word instance handles larger systems. Both widths
use the same elimination order and reserve their maximum index for unassigned
columns. The pivot list and numerical coefficients retain their earlier layouts.

The [paired 0.9.8 method](#rank-assembly-storage-in-098) isolates rank
preparation on macOS arm64 with Rust 1.97.0. Peak live heap fell from 118,784
to 115,580 bytes at 1,000 elements, from 1,260,704 to 1,228,700 bytes at
10,000, and from 6,106,528 to 5,946,524 bytes at 50,000. That is a 2.5–2.7%
reduction. Paired rank timings were within 0.7% of 0.9.8 across the three
fixtures. Full sweep heap peaks and allocation counts agreed with the baseline.
A replay matched 1,668,318 voltage/current probes, residuals and iteration
counts across 303 samples. The rank regression exercises both owner widths.

## Qualification from the 0.9.9 source

The Rust 1.97.0 release CLI replay on macOS arm64 matched the independent
rational solution for 6,144 operating-point and 30,720 sweep probes. The
flat and hierarchical controlled-source decks used both documented tolerance
settings. The largest printed discrepancies were 4.238 × 10⁻¹² V and
4.969 × 10⁻¹³ A. Every probe met the existing gate. [Rational reference and commands](modified-nodal-analysis.md#independent-qualification)

The hosted Linux run used publish source `a5412114e8de2715751134331d9d29ad7a54e8f5`.
All nine native holdouts returned zero and fit the recorded Linux timing and
RSS ceilings. The DHAT counters also fit the existing call and byte ceilings.
The run retains host identity, sample records and all 60 allocation profiles.
[Linux workload receipt](https://github.com/ryancinsight/electra/actions/runs/47240388920)

| Workload | Maximum elapsed / limit | Maximum sampled RSS / limit | Allocation calls | Allocated bytes |
| --- | ---: | ---: | ---: | ---: |
| Linear circuit | 23.868 / 32 ms | 23.379 / 32 MiB | 27,656 | 11,457,831 |
| Nonlinear suite | 9.929 / 16 ms | 23.379 / 32 MiB | 714 | 105,372 |
| Four-layer board | 12,970.731 / 16,384 ms | 555.988 / 1,024 MiB | 14,492,418 | 2,847,963,637 |

The same published commit passed all nine holdouts against the existing
Windows ceilings on a hosted Windows Server 2025 runner with an AMD EPYC
9V74 and four logical CPUs. The build used Rust 1.97.0 and the verified KiCad
9.0.2 installer. Each workload ran once to warm up and three times for
measurement. Windows peak committed memory comes from the Job Object.
The artifact records this host separately from the earlier Core Ultra 9
285K calibration. [Windows workload receipt](https://github.com/ryancinsight/electra/actions/runs/47244239652)

| Workload | Maximum elapsed / limit | Maximum peak committed / limit |
| --- | ---: | ---: |
| Linear circuit | 28.440 / 64 ms | 8.098 / 16 MiB |
| Nonlinear suite | 24.129 / 128 ms | 0.871 / 2 MiB |
| Four-layer board | 13,580.490 / 32,768 ms | 289.793 / 512 MiB |

All six rebuilt archives matched the SHA-256 digests in the crates.io index.
The same run passed the frozen beta API checks for all six libraries and
uploaded the archives and checksum receipt. GitHub subsequently marked the
overall run cancelled. [Package and API receipt](https://github.com/ryancinsight/electra/actions/runs/47241013861)

Both published consumers pass against the exact 0.9.9 registry archives.
The strict provider dependency audit remains open. [Consumer receipt](../integrations/README.md#published-consumer-qualification)

## Compact anchoring stack in 0.9.10

The network anchor check uses the same index width as the compiled CSR
topology. A compact graph stores each pending node in four bytes. A wide graph
uses machine-word indices. The most recently discovered neighbour is visited
without placing it on the stack. The same traversal preserves branch order
and reports the lowest unanchored node.

On macOS arm64 with Rust 1.97.0, a counting system allocator measured
preparation after fixture construction. The free-hub fixture places the only
prescribed potential at the last leaf, so traversal must queue the adjacent
free leaves together. Allocation traffic includes allocations released during
preparation. Peak and retained heap were unchanged on these fixtures.

| Fixture | Nodes | 0.9.9 allocated bytes | 0.9.10 allocated bytes | Bytes saved |
| --- | ---: | ---: | ---: | ---: |
| Chain | 40,000 | 3,425,456 | 3,425,424 | 32 |
| Mesh | 40,000 | 4,522,744 | 4,391,688 | 131,056 |
| Fixed hub | 40,000 | 2,872,752 | 2,872,720 | 32 |
| Free hub | 40,000 | 4,648,496 | 4,124,224 | 524,272 |
| Free hub | 200,000 | 22,194,224 | 20,097,088 | 2,097,136 |

The chain and fixed-hub fixtures each made one fewer allocation. Two
same-process timing trials each used 44 alternating pairs per fixture.
Preparation was 1.7–3.5% faster on the chain and 3.0–6.3% faster on the
fixed hub. It was 0.6–1.6% slower on the mesh and 2.1–2.7% slower on the
free-hub fixtures. Prepared solve timings were within 1.1% of 0.9.9.

The 2,048-case generated replay produced identical potentials, physical
reactions, residuals, sweep counts and error indices. The compact and wide
index regression also passed.

## Compact prescribed-boundary entries in 0.9.11

Prepared networks store each boundary branch as an index and one orientation
bit. The compact topology uses four bytes per entry. The wide topology uses
a machine word. Anchoring and RHS assembly share the same decoder and keep
the original input order. The borrowed branch remains the source of the
conductance and physical residual, with no duplicated weight storage.

A counting system allocator measured Rust 1.97.0 release builds on macOS
arm64 after constructing the inputs. The 200,000-node star prescribes its
hub and every eleventh node. Peak and retained heap fell by the same amount
on every fixture. The prepared solve made zero heap allocations.

| Fixture | Nodes | 0.9.10 peak bytes | 0.9.11 peak bytes | Bytes saved |
| --- | ---: | ---: | ---: | ---: |
| Chain | 40,000 | 2,745,416 | 2,716,324 | 29,092 |
| Mesh | 40,000 | 3,580,624 | 3,522,728 | 57,896 |
| Fixed hub | 40,000 | 2,192,712 | 2,047,260 | 145,452 |
| Free hub | 40,000 | 2,919,944 | 2,919,940 | 4 |
| Fixed hub | 200,000 | 10,963,632 | 10,236,360 | 727,272 |

Two same-process timing trials each used 44 alternating pairs. Preparation
was 3.0–4.3% faster on the fixed-hub stars and 0.7–1.1% faster on the chain.
The mesh and free-hub preparation took up to 1.8% longer. A single checked
sweep took 5.9–7.2% longer on the 40,000-node fixed hub and 0.4–0.7% less
time on the 200,000-node fixed hub. Other solve timings varied from −0.4%
to +2.3%.

The 2,048-network replay matched full potential and reaction values, residuals,
sweep counts and error indices byte for byte. The width regression replays
both prescribed endpoint orientations in the original branch order.

All six 0.9.11 crates published from
`51d65ffd9bebf5bfb28bdc1eaa03f301f36a8cee`. The registry replay verified the
`electra-network` and `electra-board` archives against their resolved
checksums and the published commit. All three downstream tests passed against
the released CFDrs and Kwavers Driver crates.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47392600467) ·
[Consumer replay and lock](https://github.com/ryancinsight/electra/actions/runs/47393219238)

## Packed independent rows in 0.9.12

When every neighbour of a free node is prescribed, preparation stores its
node and diagonal using the compiled index width. The compact entry is
12 bytes, down from 16 bytes. The RHS assembly still uses the packed
boundary references and preserves input order. The shared Gauss–Seidel
kernel specializes an empty neighbour iterator, so the independent sweep
does not walk CSR row slices.

A counting system allocator measured Rust 1.97.0 release builds on macOS
arm64, excluding input construction. Each timing range covers three
same-process trials with 44 alternating pairs per trial.

| Fixed-hub fixture | 0.9.11 peak bytes | 0.9.12 peak bytes | Peak reduction | Checked sweep time |
| --- | ---: | ---: | ---: | ---: |
| 40,000 nodes | 2,047,260 | 1,901,808 | 7.1% | 3.6–5.1% faster |
| 200,000 nodes | 10,236,360 | 9,509,088 | 7.1% | 2.7–3.1% faster |

Retained heap fell by the same amount as peak heap on both fixtures. The
chain, mesh and free-hub fixtures kept their measured heap usage. Their
checked sweep timings varied from 1.4% faster to 0.6% slower. The
2,048-network output replay matched byte for byte. The compact and wide
independent rows retain the sign of zero and produce the same division bits.

A separate set of direct paired trials against 0.9.10 used the same
fixed-hub fixtures. The checked sweep was 1.8–2.1% faster at 40,000 nodes
and 2.6–3.1% faster at 200,000 nodes.

All six 0.9.12 crates published from
`5db8f4463d914fb2ee18891262583245e7f44d88`.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47398053151)

All three released CFDrs and Kwavers Driver tests passed on the registry
archives. The replay matched the checksums and recorded source for
`electra-network` and `electra-board`.
[Downstream replay and lock](https://github.com/ryancinsight/electra/actions/runs/47399311905)

## Independent network preparation in 0.9.13

The topology compiler allocates CSR offsets only on the first branch
between two free nodes. In a network without those branches, a free node
has a positive diagonal exactly when it has a prescribed neighbour.
The compiler uses the diagonal to check anchoring in node order.
Shared row collection specializes to a constant-size iterator for
independent rows and uses the existing CSR cursor for coupled rows.

A counting system allocator measured Rust 1.97.0 release builds on
macOS arm64, excluding input construction. Heap traffic counts all bytes
requested during a preparation, including temporary allocations.
Each timing range covers three same-process trials with 44 alternating
pairs per trial against 0.9.12.

| Fixture | 0.9.12 heap traffic | 0.9.13 heap traffic | Preparation time | Checked sweep time |
| --- | ---: | ---: | ---: | ---: |
| 40,000-node fixed hub | 2,581,816 B | 2,221,808 B | 25.6–26.8% faster | 2.4–6.9% slower |
| 200,000-node fixed hub | 12,909,096 B | 11,109,088 B | 24.8–26.3% faster | 0.1% faster to 0.8% slower |
| 40,000-node chain | 3,396,332 B | 3,396,332 B | 7.9–11.0% faster | 0.4–3.2% slower |
| 200 × 200 mesh | 4,333,792 B | 4,333,792 B | 15.7–17.2% faster | 0.1–3.3% slower |
| 40,000-node free hub | 4,124,220 B | 4,124,220 B | 7.0–20.4% faster | 1.0% faster to 1.5% slower |

Peak and retained heap matched 0.9.12 on all five fixtures. Both fixed
hubs dropped from ten preparation allocations to eight, and all five
fixtures retained zero allocations per checked sweep. The 2,048-network
output replay matched byte for byte. The independent anchoring regression
covers subnormal positive conductance and the precedence of a floating
node over an overflowing diagonal.

All six 0.9.13 crates published from `6c5fa58880cd2f9e1d94ca6ed4051e7fb51e09f4`.
The registry replay matched the checksums and recorded source of
`electra-network` and `electra-board`. All three tests passed against the
released CFDrs and Kwavers Driver consumers. The run retains the resolved
lockfile, archive receipt and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47860655025) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47861650349)

## Stationary DC sweeps in 0.9.14

When no branches connect free nodes, the free potentials and physical
branch currents are identical on every sweep. A network that fails physical
conservation can return its unchanged residual at the sweep budget after
one sweep. If it passes, each requested callback still receives the physical
residual, reactions, potentials and consecutive sweep number. At exhaustion,
the final callback's residual remains the reported value.

The shared residual scan specializes whether it records the maximum and
clears the free reactions. It does both in the conservation scan for an
independent network or the last allowed sweep. Coupled solves continue
updating their potentials in order. Prepared workspace storage is unchanged.

Rust 1.97.0 release builds were paired in the same process on macOS arm64
against 0.9.13. Ranges cover three trials with 44 alternating pairs per trial.
The two retry fixtures prescribe a 1e16 V hub with 1 S spokes and give each
free node a 1 A injection. The rounding-limited fixture permits zero error.
The checked fixture permits 1 A of physical residual and its callback accepts
on sweep 101.

| Fixture | Paired change in solve time |
| --- | ---: |
| 40,000-node fixed hub, 101-sweep budget, rounding-limited | 63.2–64.2× speedup |
| 40,000-node fixed hub, callback accepts on sweep 101 | 85.5–87.4× speedup |
| 40,000-node fixed hub, one-sweep budget | 0.5–1.8% faster |
| 200,000-node fixed hub, one-sweep budget | 5.8–6.5% faster |
| 200 × 200 mesh, one-sweep budget | 2.5–3.1% faster |
| 40,000-node chain, one-sweep budget | 5.2–6.1% faster |

A separate 4,400-node coupled chain reached the default tolerance in 598
sweeps in both versions and took 1.3–1.8% longer in the candidate.

The 2,048-network replay matched 0.9.13 byte for byte. The callback and
physical-rejection regression independently checks both failure residuals,
the physical residual seen by later callbacks, and success after a rejected
solve.

Counting-allocator runs found the same peak and retained heap for both
fixed hubs, the 40,000-node chain and the mesh. The prepared solver
allocated nothing during a checked sweep on all four fixtures.

All six 0.9.14 crates published from `91d88a72a51bc4ce7fef6fa1da03314f4be1f708`.
The released CFDrs and Kwavers Driver replay verified the `electra-board` and
`electra-network` checksums and source commit. All three downstream tests
passed. The run retains the resolved Cargo lockfile, registry receipt and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47872070696) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47873778949)

## Reused DC workspace in 0.9.15

Independent DC rows finish their physical solve in one sweep. They reuse
the right-hand-side buffer to accumulate the absolute flux scale, then
refill the buffer on the next solve. Coupled rows keep separate buffers
so the right-hand side remains available for every sweep. The solver
selects a statically specialized workspace layout once per solve.
A nonfinite independent right-hand side yields a nonfinite flux at a
prescribed neighbour and is detected by conservation before any callback.

Peak and retained heap were identical within each preparation profile.
A counting allocator on macOS arm64 measured Rust 1.97.0 release builds
against 0.9.14. The fixed hubs each made one fewer allocation, and
all fixtures retained zero allocations during a checked sweep.

| Fixture | 0.9.14 peak and retained heap | 0.9.15 peak and retained heap | Checked sweep time |
| --- | ---: | ---: | ---: |
| 40,000-node fixed hub | 1,901,808 B | 1,581,808 B | 1.1–1.8% slower |
| 200,000-node fixed hub | 9,509,088 B | 7,909,088 B | 1.2–2.8% faster |
| 200 × 200 mesh | 3,522,728 B | 3,522,728 B | 0.6–0.9% faster |
| 40,000-node chain | 2,716,324 B | 2,716,324 B | 0.8–1.3% faster |
| 40,000-node free hub | 2,919,940 B | 2,919,940 B | 0.5% faster to 0.7% slower |

Timing ranges cover three same-process trials of 44 alternating pairs.
At default tolerances, a separate 4,400-node coupled chain reached the same
598 sweeps and was 4.1–4.9% faster. The 40,000-node fixed hub reached the
default tolerance in one sweep and varied from 2.9% faster to 7.2% slower.

The 2,048-network replay matched 0.9.14 byte for byte. The recovery
fixture checks RHS overflow, flux-scale overflow and the exact potentials
and reactions after changing prescribed values and injections.

All six 0.9.15 crates published from `252664c6ce9d4388e6af0afb28b07bab4ba4faf8`.
The released CFDrs and Kwavers Driver replay matched the recorded source
and registry checksums for `electra-board` and `electra-network`. All
three downstream tests passed. The replay retains the resolved lockfile,
archive receipt and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47883185173) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47883900947)

## Compact CSR row cursors in 0.9.16

Coupled DC networks use the same index width for temporary CSR offsets and
their compiled adjacency. The builder selects the width before stamping
branches, using the node count and two entries per branch as bounds.
Both widths share the algorithm that turns row degrees into write positions
and then CSR offsets. MNA uses the same algorithm through the existing
machine-word cursor API.

A counting allocator measured Rust 1.97.0 release builds on macOS arm64,
excluding input construction. Heap traffic includes all requests during
preparation. Timing ranges cover three same-process trials with 44
alternating pairs per trial against 0.9.15.

| Fixture | 0.9.15 heap traffic | 0.9.16 heap traffic | Preparation time | Checked sweep time |
| --- | ---: | ---: | ---: | ---: |
| 40,000-node chain | 3,396,332 B | 3,236,328 B | 10.9–12.9% faster | 0.3–1.7% slower |
| 200 × 200 mesh | 4,333,792 B | 4,173,788 B | 8.4–9.2% faster | 0.1% faster to 0.4% slower |
| 40,000-node free hub | 4,124,220 B | 3,964,216 B | 13.6–15.4% faster | 0.2% faster to 0.3% slower |
| 200,000-node chain | 16,981,812 B | 16,181,808 B | 13.1–13.5% faster | 0.2–0.9% slower |
| 40,000-node fixed hub | 1,901,808 B | 1,901,808 B | 10.8–12.9% faster | 0.1–3.4% slower |

Peak and retained heap matched 0.9.15 on all five fixtures. Preparation
retained the same allocation counts, and each checked sweep allocated
nothing. The 2,048-network replay matched 0.9.15 byte for byte. The
compact cursor tests cover the largest representable end offset and
prefix overflow. The width parity tests run both preparations from branches.

All six 0.9.16 crates published from `3cdd0aff89cda9c49bb379bed0718024a6313fb7`.
The published CFDrs and Kwavers Driver replay verified the source and
registry checksums for `electra-board` and `electra-network`. All three
downstream tests passed. The run retains the lockfile, archive receipt
and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47892118650) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47892728423)

## Compact MNA rank coefficients in 0.9.17

Controlled-source MNA rank verification stores each assembled input term
as a 32-bit column and an exact double-precision coefficient when the
system dimension fits. The 12-byte entry is shared with compact DC
adjacency. Larger systems retain machine-word columns. Both layouts run the
same elimination algorithm, and saved pivot rows retain the machine-word
layout used during elimination.

A counting allocator measured isolated rank verification on macOS arm64
with Rust 1.97.0, using the ten-element controlled-source cell and the
[direct-factor stop](#rank-assembly-storage-in-098). The input is parsed
before measurement. The time range covers three trials of 44 alternating
pairs against 0.9.16.

| Elements | 0.9.16 peak heap | 0.9.17 peak heap | Rank preparation time |
| --- | ---: | ---: | ---: |
| 1,000 | 115,580 B | 109,180 B | 3.2% faster to 0.7% slower |
| 10,000 | 1,228,700 B | 1,164,700 B | 0.8–2.3% faster |
| 50,000 | 5,946,524 B | 5,626,524 B | 1.8% faster to 0.7% slower |

The isolated peak fell by 5.2–5.5% with unchanged allocation counts.
The full sweep peak stayed at 3,531,192 B for 10,000 elements and
17,643,192 B for 50,000 elements. Preparation times varied from 1.4%
faster to 1.6% slower. The later Krylov workspace sets the full sweep peak.

The controlled-source replay matched 1,668,318 named voltage and current
probes across 303 samples, as well as excitation values, residuals and
iteration counts. The 2,048-network replay also matched byte for byte.
The entry regression verifies signed zero, subnormal values, NaN payloads
and the maximum stored index.

All six 0.9.17 crates published from `3a4461071d4578f34e3414968146b8c770810032`.
The released CFDrs and Kwavers Driver replay verified the source and
registry checksums for `electra-board` and `electra-network`. All three
downstream tests passed. The run retains the lockfile, archive receipt
and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47902272788) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47902890820)

## Compact MNA pivot ends in 0.9.18

Saved pivot rows share the 12-byte indexed entry with MNA assembly and
DC adjacency when all possible row-end offsets fit in 32 bits. For
`n` unknowns excluding ground, the kth pivot leaves at most `n - k`
unassigned columns. The sum is bounded by `n(n - 1)/2`. Systems above
that bound keep machine-word pivot offsets and can still use compact
assembled columns. One statically specialized elimination algorithm
handles all three combinations.

The counting allocator used the controlled-source fixture and
[direct-factor stop](#rank-assembly-storage-in-098) on macOS arm64 with
Rust 1.97.0. Timings cover three trials of 44 alternating pairs against
0.9.17. Input parsing was outside the measurements.

| Elements | 0.9.17 peak heap | 0.9.18 peak heap | Rank preparation time |
| --- | ---: | ---: | ---: |
| 1,000 | 109,180 B | 105,980 B | 0.5–1.1% slower |
| 10,000 | 1,164,700 B | 1,132,700 B | 1.9% faster to 3.4% slower |
| 50,000 | 5,626,524 B | 5,466,524 B | 0.3% faster to 0.6% slower |
| 150,000 | 17,665,820 B | 17,665,820 B | 1.9–2.6% faster |

The 150,000-element fixture exercises the machine-word pivot fallback.
Allocation counts matched at every size. The full sweep peak matched at
10,000 and 50,000 elements. Full sweep preparation took 0.3–1.6% more
time at 10,000 elements and 0.1–0.6% less time at 50,000 elements.

The controlled-source replay matched 1,668,318 named voltage and current
probes across 303 samples, along with the excitations, residuals and
iteration counts. The rank tests exercise all three storage combinations
and check the last dimension for which 32-bit pivot offsets can hold
the worst-case fill-in.

All six 0.9.18 crates published from `4f070f6afcc624c975d100e1847b6da8edd8e340`.
The released CFDrs and Kwavers Driver replay verified the source and
registry checksums for `electra-board` and `electra-network`. All three
downstream tests passed. The run retains the lockfile, archive receipt
and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47924953893) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47925500308)

## Compact MNA assembly offsets in 0.9.19

MNA rank assembly and DC topology use the same in-place indexed CSR cursor.
The existing machine-word cursor remains available. MNA uses 32-bit offsets
when the sum of conservative stamp bounds fits. The bound allows four
entries per resistor or controlled current stamp and six per voltage
source. For compact columns, separate bounds select the assembly offset
and saved pivot widths. Systems with machine-word columns use machine-word
assembly offsets and pivot ends.

The counting allocator used the controlled-source fixture and
[direct-factor stop](#rank-assembly-storage-in-098) on macOS arm64 with
Rust 1.97.0. Timings cover three trials of 44 alternating pairs against
0.9.18. Input parsing was outside the measurements.

| Elements | 0.9.18 peak heap | 0.9.19 peak heap | Rank preparation time |
| --- | ---: | ---: | ---: |
| 1,000 | 105,980 B | 102,772 B | 2.9% faster to 0.5% slower |
| 10,000 | 1,132,700 B | 1,100,692 B | 1.2–3.0% faster |
| 50,000 | 5,466,524 B | 5,306,516 B | 1.6–3.2% faster |
| 150,000 | 17,665,820 B | 17,185,812 B | 0.2–1.0% slower |

The isolated peak fell by 2.7–3.0%. Allocation counts matched at every size.
The full sweep peak matched at 10,000 and 50,000 elements. Full sweep
preparation was 1.9–3.5% faster at 10,000 elements and 1.5–3.8% faster
at 50,000 elements in these trials.

The controlled-source replay matched 1,668,318 named voltage and current
probes across 303 samples, along with the excitations, residuals and
iteration counts. Rank tests cover all five supported storage
combinations and the compact offset guard.

All six 0.9.19 crates published from `bf735cd333820a0383140f3a83db42cfd9d26271`.
The released CFDrs and Kwavers Driver replay verified the source and
registry checksums for `electra-board` and `electra-network`. All three
downstream tests passed. The run retains the lockfile, archive receipt
and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47929368687) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47930229790)

## Budget-sized MNA Krylov bases in 0.9.20

Electra selects an Athena GMRES basis width of 1, 2, 4 or 8 when that
width covers the entire point's iteration budget. Budgets of 9 and
higher keep the 16-step restart. Each solve dispatches to the same
const-generic adapter. Subsequent sweep points, cold retries and
correction solves reuse the selected workspace.

Measured full MNA sweep preparation using the controlled-source
fixture on macOS arm64 with Rust 1.97.0. The counting allocator
excludes parsing. Timing ranges span three trials of 44 alternating
pairs against 0.9.19. The allocation counts matched in each pair.

| Elements | Arnoldi budget | 0.9.19 peak heap | 0.9.20 peak heap | Preparation time |
| --- | ---: | ---: | ---: | ---: |
| 10,000 | 1 | 3,531,192 B | 1,608,192 B | 0.7–1.7% faster |
| 10,000 | 2 | 3,531,192 B | 1,736,280 B | 1.0% faster to 1.2% slower |
| 10,000 | 4 | 3,531,192 B | 1,992,504 B | 0.4% faster to 0.6% slower |
| 10,000 | 8 | 3,531,192 B | 2,505,144 B | 0.2–0.9% faster |
| 10,000 | Default | 3,531,192 B | 3,531,192 B | 0.9–1.4% slower |
| 50,000 | 1 | 17,643,192 B | 8,040,192 B | 1.5–4.3% faster |
| 50,000 | 2 | 17,643,192 B | 8,680,280 B | 3.5% faster to 0.8% slower |
| 50,000 | 4 | 17,643,192 B | 9,960,504 B | 0.1–2.4% faster |
| 50,000 | 8 | 17,643,192 B | 12,521,144 B | 0.0–1.4% faster |
| 50,000 | Default | 17,643,192 B | 17,643,192 B | 0.6% faster to 1.8% slower |

Budget 9 also matched the previous peak heap at both fixture sizes.
The specialized solvers added 32 KiB of machine code to the macOS
arm64 release CLI. Preparation timings do not measure solve throughput.

The paired sweep replay matched 10,010,004 named voltage and current
probes across 1,824 solved points and 18 terminating errors. It covered
budgets 1 through 9, 16, 17 and the default. The solver regression
compares reports and solution bits to a 16-step workspace at budgets 1
through 17, with reuse across shorter remaining budgets.

All six 0.9.20 crates published from `fae2f85eff04f8944e1f8498987c0e5f83ea79f9`.
The released CFDrs and Kwavers Driver replay verified the source and
registry checksums for `electra-board` and `electra-network`. All three
downstream tests passed. The run retains the lockfile, archive receipt
and test log.
[Publication](https://github.com/ryancinsight/electra/actions/runs/47937118603) · [Downstream replay and receipt](https://github.com/ryancinsight/electra/actions/runs/47937552653)
