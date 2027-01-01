# Electra engineering audit · 2026-12-31

The review started at `35cfd22`. [PR #462](https://github.com/ryancinsight/electra/pull/462) added K cards during review. The acceptance baseline below includes it at `884a9146dac9756686ef8f3afbea6f29187229e4`. The [capability matrix](docs/parity-gap-analysis.md) distinguishes implementation, validation and competing workflows. The [release decision](docs/release-cohort.md) covers the seven-package graph.

## Defects and acceptance

### Circuit 0.18.1 · [#508](https://github.com/ryancinsight/electra/issues/508)

At `9b8da217`, D1 TEMP=-273.15 reports a combined IS, N, EG, XTI or temperature error. Two modules independently encode the Celsius offset. Route absolute readings through Aequitas and DTEMP through TemperatureDifference before device construction. The solver receives typed kelvin values. No parser work enters Newton iterations.

`netlist_temperature` covers adjacent representable inputs, conflicting and nonfinite readings, invalid control updates without another solve, and three equivalent diode decks. At 358.15 K and 0.125 V the independent source-current reference includes the 1 pS shunt. The optimized suite passes. Two debug tests exceeded 60 seconds during development ([#509](https://github.com/ryancinsight/electra/issues/509)). Registry validation remains open.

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
- Four standalone Cargo integration locks resolve. The KiCad integration runs separately. The strict inherited dependency gate remains open for libm and typenum. Live PSP103 OSDI, vendor full-wave comparisons and interactive editor parity remain unverified.

## Release and consumer risks

All seven prior registry checksums matched. A fresh locked consumer reproduced #464 with AC 0.13.0. Forced patch comparisons found four breaking lint categories each for AC and Circuit and one for Board. Providers exposed through Board Field and Review require coordinated updates. Normal pre-1.0 compatibility-line comparisons skip all 260 lints on those transitions. The forced patch checks against the frozen beta and 884a914 each exercise 229 lints per applicable crate and skip 31. See [migration instructions](CHANGELOG.md).

Kwavers Driver 0.8.0 passes 539 library tests on the original dependency graph. Updating the Electra lines in isolation exposed four stale assertions about thermal relief, mounting inset, DRC parsing and via spacing. Migrating the test expectations restored 539 passes. This rehearsal uses local paths. [#443](https://github.com/ryancinsight/electra/issues/443) tracks final CI, registry receipts, registry-only replay and actual adoption. CFDrs uses the unchanged Network API. Keep the optional external model work separate in [#433](https://github.com/ryancinsight/electra/issues/433).
