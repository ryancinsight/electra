# electra Atlas v1 release handoffs

Atlas audited [`b17666d8`](https://github.com/ryancinsight/electra/commit/b17666d830a6e36337ff692e75d5f791e130ac29) on 2026-12-02. Default [`39f916b9`](https://github.com/ryancinsight/electra/commit/39f916b9f0a8ea0a100d8291b03bf39ca262c43a) is a separate candidate (docs(release): Record candidate evidence). Compare its manifest changes before moving Atlas. Start with **0.9.4 → next verified 0.9.x → v1 prereleases** and choose exact package candidate numbers through the local release plan.

[Atlas provider and consumer contracts](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/README.md#provider-changes-and-consumer-acceptance) · [Atlas patch sprint checklist](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md) · [Full crate dependency inventory](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/dependencies.tsv)

## Dependency backlog

- Incoming gates **F02, F06, F07, F16, F17**. Inspect the actual dependency version, source and activated feature before changing a product path.
- Outgoing gates **F20**. Both published consumers passed from a clean registry graph against Electra 0.9.9. The 0.9.9 candidate also passed all nine Windows capacity holdouts. Repeat both replays when the candidate changes. [Windows receipt](https://github.com/ryancinsight/electra/actions/runs/47244239652) [Consumer receipt](https://github.com/ryancinsight/electra/actions/runs/47240229295) Schedule the private placement study only after the Kwavers Driver handoff.

## Release checklist

- [ ] Select the next local patch or an existing artifact for evidence-only work. Record the source, resolved crate graph and acceptance target for typed network and board artifact closure, field and manufacturing readback.
- [ ] Close the required incoming gates for the selected crate and run the normal product path. Record native target/device, independent oracle and clean consumer evidence where required.
- [ ] Close the named outgoing handoffs. Record the reviewed artifact or Git revision, consumer lock, enabled feature and acceptance output. Repeat when a dependency or support claim changes.
- [ ] Close the next local minor gate with the compatible provider adoption and publish rehearsal where applicable. Record an individual row for each additional patch sprint and use the local release ledger for the package version.
- [ ] At beta freeze the supported crate, file, binding or application contracts. At RC rerun required consumer and platform paths against the exact release artifacts. Promote the stable line when its local and Atlas handoff exits pass.

## Atlas sprint checkpoints

Use these integration sprint numbers when recording cross-repo evidence. Add the actual local package version, exact revision and target in the same record. The member’s release ladder determines which local patch or minor carries each change.

| Atlas sprint | Deliverable or consumer proof |
| --- | --- |
| [v0.1.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v01x--establish-the-scope-exact-baseline-and-owners) | Check Atlas pin vs local release branch and record any source or manifest drift. |
| [v0.2.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v02x--freeze-the-first-provider-contracts) | Qualify Aequitas native dimension algebra and affine boundary conversions (F02). |
| [v0.3.1](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Leto sparse storage and pivot/permutation correctness with bounded memory (F06). |
| [v0.3.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Athena LSQR/MINRES and rectangular operator contracts on the selected numerical cohort (F07). |
| [v0.4.8](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Qualify Moirai WebView artifact and Metis host event/IPC adoption on actual targets (F05/F17). |
| [v0.5.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v05x--release-the-contracts-currently-holding-downstream-products) | Qualify Electra 0.9.4 artifact identity and Windows capacity and replay CFDrs 1D adoption (F20). |
| [v0.5.6](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v05x--release-the-contracts-currently-holding-downstream-products) | Qualify Iris coordinates, field stride/order and unit readback in Metis, RITK and Electra (F16). |
| [v0.5.7](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v05x--release-the-contracts-currently-holding-downstream-products) | Qualify Metis installed host lifecycle and capture real OS/device artifacts (F17). |
| [v0.6.0](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v06x--exercise-the-assembled-product-paths) | Run AsterSlice multi-series open, orientation, measurement, de-identification, export and reopen (F17/F18). |
| [v0.7.1](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v07x--qualify-cross-product-interoperability-and-distribution) | Dry-run the exact publishable package closure or rebuild the declared Git source from an external checkout. |
| [v0.9.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v09x--prepare-stable-candidates-and-the-graph-freeze) | Compare the supported public API and file compatibility against the local release baseline. |
| [v0.9.4](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v09x--prepare-stable-candidates-and-the-graph-freeze) | Install the declared artifacts independently and retain consumer feature, version and source evidence. |

## Crates at the audited pin

| Package | Version | Publication setting | Local required dependencies |
| --- | --- | --- | --- |
| [`electra-ac`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/crates/electra-ac/Cargo.toml) | 0.9.4 | publish permitted by manifest | `electra-network` |
| [`electra-board`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/crates/electra-board/Cargo.toml) | 0.9.4 | publish permitted by manifest | — |
| [`electra-board-field`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/crates/electra-board-field/Cargo.toml) | 0.9.4 | publish permitted by manifest | `electra-ac`, `electra-board` |
| [`electra-circuit`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/crates/electra-circuit/Cargo.toml) | 0.9.4 | publish permitted by manifest | `electra-ac`, `electra-network` |
| [`electra-iris-ac`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/integrations/iris-ac/Cargo.toml) | 0.9.0 | publish=false | `electra-ac`, `electra-schematic` |
| [`electra-leto-direct`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/integrations/leto-direct/Cargo.toml) | 0.9.0 | publish=false | `electra-ac`, `electra-circuit` |
| [`electra-metis-probe`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/integrations/metis-probe/Cargo.toml) | 0.9.0 | publish=false | `electra-ac`, `electra-board`, `electra-board-field`, `electra-circuit`, `electra-iris-ac`, `electra-schematic` |
| [`electra-network`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/crates/electra-network/Cargo.toml) | 0.9.4 | publish permitted by manifest | — |
| [`electra-place-study`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/integrations/place-study/Cargo.toml) | 0.9.0 | publish=false | — |
| [`electra-schematic`](https://github.com/ryancinsight/electra/blob/b17666d830a6e36337ff692e75d5f791e130ac29/crates/electra-schematic/Cargo.toml) | 0.9.4 | publish permitted by manifest | — |
