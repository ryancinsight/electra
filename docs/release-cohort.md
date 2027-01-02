# Release decisions

## January 2027 · adaptive ultrasound and shared electronics (#599)

The independent merge of #562 reserves its original version numbers. Publish AC 0.17.0 and Board 0.14.0 before Board Field 0.19.0 and Circuit 0.21.0. Review 0.6.0 follows both. Each package changes public Rust type identity directly or through its providers. Network and Schematic stay on their indexed versions. See the [migration notes](../CHANGELOG.md). Kwavers must resolve this cohort from the registry before its driver and transducer releases.

## January 2027 · transient output and Board fixes (#538)

The [five archive receipts](https://github.com/ryancinsight/electra/issues/538#issuecomment-8299839778) cover the sources at 6db57818. Rebuild just those packages to compare compressed archives. Repackaging Network or Schematic locally also changes their checksums in dependent lockfiles.

| Package | Previous → released | Compatibility |
| --- | --- | --- |
| AC | 0.15.0 → 0.16.0 | Public modal displacements carry complex length instead of a raw complex number. |
| Board Field | 0.17.0 → 0.18.0 | Layer-aware ampacity changes the board argument. Shared material types follow AC 0.16. Thermal specifications add edge convection. |
| Circuit | 0.19.0 → 0.20.0 | The Transient struct becomes an alias of TransientRun with owned samples. Readings replaces tuple vectors and exhaustive StudyError matches need another arm. Modal output and element acceleration literals require the per-mode and summed velocity fields. Photodiodes separate surface and bulk currents and return checked results. Packed output, controller support, the additive BSIM-CMG model and nonlinear analyses share the same version. |
| Board | 0.13.1 → 0.13.2 | Compatible fixes plus new stackup, IPC-2581, guard-ring and shaped clearance APIs. These additions exceeded the planned patch scope. The published version is immutable. |
| Review | 0.4.0 → 0.5.0 | Public arguments include NonlinearCircuit and switching types. The new dependency must agree with callers on their Rust type identity. |

See the [migration notes](../CHANGELOG.md). Logic and the standalone integrations follow the new path versions. [Board Field 0.18.1](https://github.com/ryancinsight/electra/issues/538#issuecomment-8305087257) raises the Board floor to 0.13.2 for stackup imports. The Board Field patch satisfies Review 0.5.0. The clock correction (#612) follows the public ASM-HEMT addition (#583) into the next Circuit minor release. Keep Circuit out of the patch upload. Network and Schematic retain their indexed versions. Circuit and Review share the new AC and Board Field types.

The unreleased Verilog-A adapter now depends on both Circuit and VA. Import it from the private workspace crate `electra-va-circuit` instead of Circuit's semiconductor module. This keeps the normal registry dependency graph resolvable without a first upload of VA. The compiler's own release and defect gates (#433 and #524–526) remain separate. The three-platform qualification runs the same adapter parity tests.

## January 2027 · provider identity and qualification

The [release gap](https://github.com/ryancinsight/electra/issues/518) affected packaged consumers. Review could not import Ideal or call ideals, and Circuit’s wire_bundle test could not import its AC types. Rebuilding only the leaves would still resolve incompatible providers. The [publisher](https://github.com/ryancinsight/electra/actions/runs/53125200385) retained eight workspace identities after [#513](https://github.com/ryancinsight/electra/pull/513) and skipped the first VA publication. None of the five updated packages depends on VA.

| Package | Previous → released | Reason |
| --- | --- | --- |
| AC | 0.14.0 → 0.15.0 | Fixture extraction and wire bundle APIs |
| Board | 0.13.0 → 0.13.1 | Compatible bounds and audit corrections |
| Circuit | 0.18.0 → 0.19.0 | Public additions, numerical corrections, AC 0.15 |
| Board Field | 0.16.0 → 0.17.0 | Public SeriesLoop constructor takes AC Metal |
| Review | 0.3.0 → 0.4.0 | Ideal checks and exposed Circuit and Board Field types |
| Network, Schematic | 0.12.2, 0.9.24 | Unchanged relative to b62352c |

The [registry receipts](https://github.com/ryancinsight/electra/issues/518#issuecomment-8279524645) confirm AC and Board first, then Board Field and Circuit, then Review. The hosted release gate classified four pre-1.0 transitions as breaking and ran no API checks on them. Local cargo-semver-checks forced patch enforcement on all five published baselines, with 229 checks passing and 31 skipped per package. [Migration](../CHANGELOG.md) · [Model decision](osdi-evaluation.md) · [Audit](../gap_audit.md)

## December 2026 · published at 433a473

The [registry gap](https://github.com/ryancinsight/electra/issues/443) spans multiple releases of source changes under the same manifest numbers. This decision applies the existing [Atlas ADR 0068](https://github.com/ryancinsight/atlas/blob/main/docs/adr/0068-publish-on-version-change.md) and Electra's pre-1.0 version policy. It does not authorize a new publishing route. The [changelog](../CHANGELOG.md) gives migration steps.

## Decision

Use an explicit coordinated release. A patch of AC alone would retain incompatible public items under one Cargo compatibility line and leave the dependent packages bound to the older APIs. A workspace-wide bump would also republish the unchanged Network implementation. Keep the workflow triggers, provider order, permissions, trusted publisher and seven-member identity map intact.

| Package | Published → candidate | Evidence for minimum transition |
| --- | --- | --- |
| AC | 0.13.0 → 0.14.0 | Required generic parameter on `IbisTriple`, added `BeamLoad` field, replaced mixed-mode level methods |
| Board | 0.12.0 → 0.13.0 | Added required field to constructible `DrcReport` |
| Schematic | 0.9.23 → 0.9.24 | Internal KiCad connectivity fixes, including bus matching. No required public item change detected |
| Circuit | 0.17.0 → 0.18.0 | Removed noise fields and method, changed constructible reports and exhaustive errors, new AC dependency line |
| Board Field | 0.15.0 → 0.16.0 | Board and AC types cross the API. See `rail::Resistivity` and board verification inputs |
| Review | 0.2.0 → 0.3.0 | `BoardReviewSubject` and `SwitchingSubject` expose updated provider types |
| Network | 0.12.2 → unchanged | Unchanged manifest and crate tree since 9516d30. Shared README edits are documentation only |

The release graph starts with AC, Board and Schematic. Circuit depends on AC, Board Field on Board and AC, and Review on Circuit, Board, Board Field and Schematic. Use the existing Cargo release sequence. A partial upload requires checking the actual registry before retrying. Do not replace existing artifacts or infer that a tag proves publication.

## Gates

Compare each public API with its published baseline, preserve the frozen beta check, build and verify the packaged workspace, and run independent review and numerical tests against the integrated revision. Confirm the exact required CI results before merging. After publication check each index checksum, archive revision and manifest, then resolve all versions in a fresh registry-only consumer. Verify actual downstream migrations separately. The historic single-version consumer replay cannot qualify different Board and Network versions by itself.
