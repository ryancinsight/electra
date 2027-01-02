# Electra qualification · 2027-01-01

## Registry qualification at 6db57818

The [five archive receipts](https://github.com/ryancinsight/electra/issues/538#issuecomment-8299839778) cover 816 tracked payloads. The release job and the PR gate passed. Independent full-workspace testing exposed one failure in 2,093 cases, also present in the registry probe (179 of 180 passed). The old 1 GHz rise-time reference assumed homogeneous dielectric. With the substrate fraction (1 + 1/√41)/2 the 70-digit result rounded to binary64 is 1.442278161644665 × 10⁻¹⁰ s/m. Evaluating the fraction directly also avoids cancellation immediately above unit permittivity.

A consumer with Board 0.13.1 and Board Field 0.18.0 resolved but failed on six stackup imports. Board Field 0.18.1 requires Board 0.13.2. At t = 1 s, all three modal drivers accepted a half-ulp duration that changed mechanical state without clock progress. Circuit now validates the rounded endpoint before evaluation (#612). Main gained a public ASM-HEMT model after 6db57818, so the clock correction belongs to the next Circuit minor release (#599).

## Radiation response

After #581 at 889c81a, four of seven public [radiation cases](crates/electra-circuit/tests/radiation_response.rs) failed. At ζ = 10⁸ and h = 1 ns the unit ramp returned zero damper force instead of 4.6826882695 × 10⁻¹⁰ N. The [impulse moments](crates/electra-circuit/src/piezo/modal/propagation.rs) avoid cancellation and preserve the actual damping ratio near critical damping. Differentiating the convolution also preserves acceleration signs for a triangular drive at ζ = 10¹⁶, where the original force residual lost the drive to rounding. Standalone loads now commit on strictly increasing times, including adjacent representable instants. The 32-step power check compares endpoint energy rates against drive power less mechanical and radiation losses at eight steps per period. It does not assume continuously viscous loading between endpoints.

## Level 72 release review

Main advanced to 158a720 during #538 qualification. At 30bf2d8 the original seven BSIM-CMG tests pass and six new [contract tests](crates/electra-circuit/tests/bsimcmg_contract.rs) fail. With leakage disabled, M=4 produces 16 times the unit current. A model named OFF changes a four-pin drain voltage from 1.19222 V to 0.20364 V. A conflicting named LEVEL silently changes the model. The clamped lead stamps a derivative despite constant current. Invalid checked noise becomes silence.

With constant mobility, zero DIBL and negligible velocity saturation, DC current fraction gives normalized channel position. At 0.6 V drain and 0.7 V gate the old gate charge of 9.47852 × 10⁻¹⁷ C exceeds the upper sum of 9.43181 × 10⁻¹⁷ C. The [shared primitive](crates/electra-circuit/src/semiconductor/bsimcmg/physics/channel.rs) now uses the DC weight for both Ward–Dutton partitions. Endpoint bounds enclose all three charges on three bias pairs. This establishes internal consistency. Independent external model equivalence remains under #433.

## Circuit, Board and Review preflight

The local merge of 98396fb and cb848ad (tree 0a7b2f6) passes 1,533 release tests and 41 standalone consumer cases with the three staged packages. All 12 locked archives rebuild byte for byte. The 52-point PSP103 replay reaches a maximum relative output conductance error of 9.70 × 10⁻⁶ rounded up. Independent checks of the solver changes compare all nine transient fixtures with the previous owned and packed implementations. Trace bits, residuals and iteration counts agree.

Forced patch checks with cargo-semver-checks 0.51.0 against 865e928 pass 229 checks each for Board and Review. At 6db57818 AC passes 229. Circuit passes 224 with five breaking categories (added fields, enum expansion, generic methods, struct removal and field removal). Board Field passes 226 with three breaking categories (added field, argument count and generic count). Each package skips 31 checks. In automatic mode the four 0.x compatibility transitions skip all 260 checks. Review exposes Circuit types and must follow Circuit across that transition. See [release decisions](docs/release-cohort.md) and [#538](https://github.com/ryancinsight/electra/issues/538) for publication status.

## Parameter evaluation and #559 review

Five [public tests](crates/electra-va/tests/parameter_expressions.rs) failed on 58e7ffb. At 2815236 the same cases and three additional tests cover signed wrapping arithmetic, adjacent floating-point bounds, aliases, signed zero, short circuits and dependent overrides. The independent probes use 2, 16 and 17 terminals. See the [contract](docs/verilog-a-evaluation.md#7-parameter-expressions).

Review of #559 (027499e, identical merge tree at 83fdeb8) found that an escaped quote could end a continued string, a final comment could lose a newline and a generated flicker name could hide a white source. A clamped exponential also lost both the extension and directional derivative at a threshold of −800. All six new failing cases now pass. Independent release medians for 8k, 16k, 32k and 64k blank lines before a macro argument list fell from 11, 39, 152 and 625 ms to 0.061, 0.112, 0.215 and 0.435 ms at 1126d3d. The scanner consumes each physical byte once. The integrated VA and Circuit release suite at e7b373c passes 1,136 tests without skips. Registry verification remains separate under #538.

## Verilog-A evaluation

Against `fc6b14e`, nine of eleven initial derivative cases and eight of nine safety tests failed. Independent review also exposed cancellation at proportional signals, nonfinite derivative seeds, gain masking and overflowing noise integrals. The [directional oracle](scripts/verify-va-directions.py) compares exact rational results from binary64 inputs. At `dc4a21f`, 12,737 representable quotient and 17,620 angle derivatives differ by at most two and three ulps respectively. These are observed maxima. Exact cancellation and finite representable results are checked separately.

For a model with I = u² + ddt(2u), the two-terminal baseline allocates 2/6/6 times per warmed evaluation/load/charge call, and the 17-terminal baseline 12/16/16. The [external consumer](scripts/qualify-va.py) measures zero for all six at `7efae96`. Per-source scalar noise drops from eight allocations to two for one returned vector and label. A separate 1,000-name teardown retains 80,350 bytes of static labels (#553). At `de63e72`, `1.0+(1/2)` yields 1.5 as a real parameter default and 1.0 in a current contribution (#557). The workspace adapter now depends on both providers. Circuit can ship independently of VA, whose first publication remains pending. See the [decision and reproduction](docs/verilog-a-evaluation.md#6-voltage-only-execution).

## Verilog-A input safety

At `12dca96`, an empty token stream panicked and the final semicolon without EOF stalled (two-second timeout). Four public frontend regressions failed. The parser now checks for exactly one terminal EOF. Each successful advance before it consumes a token. The parser limits nested statements plus expression tree height to 64 levels, including left-associated chains. Canonical formatting adds at most one grouping pair per operator, hence up to 129 recursive productions including the leaf. This resource limit does not bound total statements or source length.

[Public regressions](crates/electra-va/tests/frontend_contract.rs) exercise 4,096 nested constructs and a 32,768-operator chain, binary64 decimal extremes and signed currents and Jacobians before and after formatting. Operator grouping follows [Verilog-AMS 2023 §4.2.2](https://accellera.org/images/downloads/standards/v-ams/VAMS-LRM-2023.pdf#page=66). The previous release predates the VA bridge. Its receipts do not cover the current workspace.

## January release

Base `5ae2724ee754077c7b9de402e9e8e27528793a5d`. [Prior release](https://github.com/ryancinsight/electra/issues/443) and Driver 0.9.0 adoption verified. [PR #522](https://github.com/ryancinsight/electra/pull/522/files) landed at `865e928680dd10dfc1320c5e404bf8ae2c499017` after integrating #513. The [release decision](docs/release-cohort.md) and [registry receipts](https://github.com/ryancinsight/electra/issues/518#issuecomment-8279524645) cover five new versions and two unchanged registry packages. VA 0.1.0 remained unpublished at this revision.

[CI](https://github.com/ryancinsight/electra/actions/runs/53117249559) ran 15 jobs and skipped four by scope. Local replay on the landed revision passed 1,767 release tests and 69 doctests. The isolated registry consumer passed 149 tests. Nextest initially flagged a possible leaked output handle in the coupling control test. The flag did not recur in 50 targeted repeats or three complete reruns. The fresh graph still inherits libm and typenum from the same providers.

## PSP103 qualification

[#514](https://github.com/ryancinsight/electra/issues/514) covers source/drain reversal, signed coefficients, bulk potential and deck behavior. On the baseline, exchanging terminals gave +746.625 and −739.671 µA. The new public suite also rejects a forward-bias XCOR pole and a reverse trial that sourced power and led to a false 5.668 V output with a 1.8 V supply. See the [52 device cases and 1,644 circuit measurements](docs/osdi-evaluation.md#4-psp103-qualification). Preserve the original equilibrium, shot-noise, saturation noise, charge derivative and partition limits. #433 continues for other models and the safe compiler.

The more complete transport law costs time. A macOS arm64 release microbenchmark of public Psp103::evaluate at 300.15 K used the default NMOS on 4,059 triples (gate −8…32 and drain −8…24 in sixteenths of a volt, bulk −0.4, 0 and 0.1 V). Each of four alternating runs timed nine batches after warmup, 24 sweeps per batch. Median cost per point was 364 ns at 5ae2724, 566 ns after the physics corrections, and 503 ns after reusing the terminal Newton field and specializing the output paths. This is a 38% increase over the old model on this grid. Recheck throughput before extrapolating to circuit workloads.

The optimization preserves the operation order and final partials, including at the iteration limit. Comparison with 0abf35e produced identical binary64 bits for 776,160 outputs (six DC quantities, two noise outputs with default flicker disabled, four charge slots with three active, sixteen capacitance entries). The extended grid uses both polarities, 250, 300.15 and 400 K, adds nominal −0.95 V and its adjacent floats, and includes both neighbors of 0 V drain bias.

## RF qualification

[#515](https://github.com/ryancinsight/electra/issues/515). A matched thru of gain ¼ can arise from gains (½,½) or (1,¼). Those splits disagree on DUT reflections. Given separate short S, open O and load a on each side, define p=O−a, q=a−S. Then the inner reflection b=(p−q)/(p+q) and t²=2pq/(p+q). Select positive DC transmission and require less than 90° of phase change per interval. The measurements cannot resolve simultaneous half-turn aliases. Reject uncertain signs, mismatched references or grids, nonpassivity and any failure to replay the standards and thru. Include a transmission zero, t²=2⁻¹⁰⁷⁴ and near-pole cases where one ulp in b distorted the open by 3.44×10⁻⁶.

Run `python3 -B scripts/verify-touchstone.py` with scikit-rf 2.3.0 and NumPy 2.6.0. Add `--registry-version 0.15.0` after publication. The external consumer checks 81,920 complex comparisons against scikit-rf and 4,812 independent ABCD coefficients across 401 samples from DC to 10 GHz. The 42 Ω / 175 ps and 67 Ω / 93 ps launches have distinct losses and parasitics. Peak absolute errors are 3.90×10⁻¹⁶ and 1.10×10⁻¹⁵ respectively (rounded up). For the measured transmissions above ¼, a complex error E implies phase error ≤asin(4E) and dB error ≤−20 log10(1−4E). This scope excludes [IEEE P370](https://scikit-rf-official.readthedocs.io/en/stable/examples/networktheory/IEEEP370%20Deembedding.html) time gating.

## Dependency audit

The baseline retained seven unused exceptions. The [locked audit](docs/architecture.md) now binds the two real exceptions to their parents, repositories and digests. Policy-only changes to the audit or its tests also select the package job. CI exercises the actual graph and rejects altered ownership or missing receipts. At the January release, eight workspace packages including zero-dependency electra-va, six Atlas providers, two inherited dependencies, zero third-party direct dependencies. The isolated Leto graph has 67 packages including 39 inherited versions. The current workspace has eleven members with the same two inherited dependencies. The strict zero gate still fails for libm and typenum under [#519](https://github.com/ryancinsight/electra/issues/519).

## Electra engineering audit · 2026-12-31

The review started at `35cfd22`. [PR #462](https://github.com/ryancinsight/electra/pull/462) added K cards during review. The acceptance baseline below includes it at `884a9146dac9756686ef8f3afbea6f29187229e4`. The [capability matrix](docs/parity-gap-analysis.md) distinguishes implementation, validation and competing workflows. The [release decision](docs/release-cohort.md) covers the seven-package graph.

## Defects and acceptance

| Issue | Contract and public regression |
| --- | --- |
| #464 | Recover either side of a transmitting fixture even at a DUT transmission zero. Reject singular inverses. Test exact binary gains and independent complex networks. |
| #466, #467, #475 | Check shape, finiteness, physical references, singularity and tolerance before certification. Exercise asymmetric references, endpoints, adjacent floats, subnormal values, rank-one poles and a gain of 1 + 2⁻⁴⁸. |
| #468 | Freeze the Touchstone v2 header before data and enforce section completion and counts. Preserve v1 noise compatibility. |
| #470 | On macOS a denied group probe after termination cannot establish either live work or successful cleanup. Retry to the existing deadline. |
| #471, #473 | Reject duplicate keys, conflicting aliases, malformed syntax and counts that round to integers. Stage real KiCad output and preserve both the board and prior report on failure. |
| #474 | Reject the entire automatic template if projected discs touch the edge or each other after rounding. Translate keepouts with the grid origin on every layer. |
| #472, #476 | Decide positive semidefiniteness by interval Schur complements with exact rational fallback. Test signed perfect pairs, adjacent common modes, both deck readers and analytic derivatives through the optimizer and deck sensitivity paths. |

## Reproduction and scope

Copy the new integration tests into an archive of the baseline without changing production sources. Run the same command in both trees.

```sh
cargo nextest run --workspace --offline --locked --release --profile ci \
  --test network_transforms --test drc_integrity --test mechanical_export --test coupled_inductors
cargo nextest run --workspace --all-features --profile ci --release --locked --offline
cargo test --locked --offline --workspace --doc
python3 -B -m unittest discover -s scripts/tests
python3 scripts/verify-touchstone.py
```

- The focused baseline fails 24 of 37 cases. The candidate passes all 37 within 1,628 release tests and passes 68 doctests on Apple silicon. The full debug baseline exceeded the 60 s per-test deadline on two switched regressions. The optimized runs retain the full inputs and deadline. The Python suite passes 37 tests with one Linux-specific skip on macOS.
- The separate tracing consumer uses scikit-rf 2.3.0 and NumPy 2.6.0. It checks 81,920 complex values across 4,096 seeded two-ports, with maximum absolute difference 3.90 × 10⁻¹⁶ rounded upwards. Independent review also rejected 1,922 rank-one poles and 3,969 impossible measurements.
- Independent exact principal minors classify 1,032 positive semidefinite and 846 indefinite decks. Repeat with a subnormal weak edge. The original implementation accepted 842 indefinite decks in the first set. Both revised readers agree with the reference. A binary-scale deck gives both components of the L1 derivative as 2⁴⁷⁷.
- Independent decimal and alias checks classify 4,971 payloads. The [real DRC replay](crates/electra-board/examples/drc_replay.rs) runs with KiCad 9.0.7 on macOS. Removing VIN adds one open connection. Failure, aliasing and prior report checks pass. Unix checks hard-link identity. Other platforms rely on canonical paths and directory-entry replacement.
- The direct dependency policy excludes tracing subscribers from workspace test dependencies. The external RF consumer records nested spans. Native suites use the existing nextest diagnostics.
- Four standalone Cargo integration locks resolve. The KiCad integration runs separately. The strict inherited dependency gate remains open for libm and typenum. At this baseline live PSP103 OSDI, vendor full-wave comparisons and interactive editor parity remained unverified.

## Release and consumer risks

All seven prior registry checksums matched. A fresh locked consumer reproduced #464 with AC 0.13.0. Forced patch comparisons found four breaking lint categories each for AC and Circuit and one for Board. Providers exposed through Board Field and Review require coordinated updates. Normal pre-1.0 compatibility-line comparisons skip all 260 lints on those transitions. The forced patch checks against the frozen beta and 884a914 each exercise 229 lints per applicable crate and skip 31. See [migration instructions](CHANGELOG.md).

Kwavers Driver 0.8.0 passes 539 library tests on the original dependency graph. Updating the Electra lines in isolation exposed four stale assertions about thermal relief, mounting inset, DRC parsing and via spacing. Migrating the test expectations restored 539 passes. This rehearsal uses local paths. [#443](https://github.com/ryancinsight/electra/issues/443) tracks final CI, registry receipts, registry-only replay and actual adoption. CFDrs uses the unchanged Network API. Keep the optional external model work separate in [#433](https://github.com/ryancinsight/electra/issues/433).
